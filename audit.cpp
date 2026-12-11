// Exhaustive, exact-value audit for [lo^3, hi^3).
// GCC/Clang with C++17 and unsigned 128-bit integers.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr Word largest_root = 60000000000ULL;
constexpr Word largest_width = 60000000ULL;

Wide cube(Word x) {
    return static_cast<Wide>(x) * x * x;
}

Word parse_root(const std::string& text) {
    Word value = 0;
    auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (text.empty() || result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
        throw std::invalid_argument("roots must be unsigned integers");
    }
    return value;
}

std::string decimal(Wide value) {
    std::string digits;
    do {
        digits.push_back(static_cast<char>('0' + value % 10));
        value /= 10;
    } while (value);
    std::reverse(digits.begin(), digits.end());
    return digits;
}

// The caller supplies an inclusive upper bound on the root.
Word integer_cube_root(Wide value, Word upper) {
    Word lower = 0;
    while (lower < upper) {
        Word middle = lower + (upper - lower + 1) / 2;
        if (cube(middle) <= value) lower = middle;
        else upper = middle - 1;
    }
    return lower;
}

std::vector<unsigned> odd_primes(Word highest_n) {
    unsigned limit = 0;
    while (Word(limit + 1) * (limit + 1) <= highest_n) ++limit;
    std::vector<bool> composite(limit + 1);
    std::vector<unsigned> primes;
    for (unsigned p = 3; p <= limit; p += 2) {
        if (composite[p]) continue;
        primes.push_back(p);
        for (Word v = Word(p) * p; v <= limit; v += 2*p) composite[v] = true;
    }
    return primes;
}

class Band {
public:
    Band(Word lo, Word hi) : high_root(hi), bottom(cube(lo)), top(cube(hi)),
                            primes(odd_primes(hi - 1)) {}

    // For n=2^v*m with odd m, sigma_3(n)=s*sigma_3(m).
    template<typename Emit>
    void enumerate(Emit emit) const {
        constexpr unsigned block_size = 1u << 16;
        std::vector<Word> cofactor(block_size);
        std::vector<Wide> product(block_size);
        Wide s = 1;
        for (Word power = 1; power < high_root; power *= 2, s = 8*s + 1) {
            Word upper = integer_cube_root((top - 1)/s, high_root);
            // 50*bottom < 53*s*m^3. Including a boundary point is harmless.
            Word lower = integer_cube_root((50*bottom)/(53*s), high_root) + 1;
            if ((lower & 1) == 0) ++lower;
            for (Word base = lower; base <= upper; base += 2*block_size) {
                unsigned count = static_cast<unsigned>(
                    std::min<Word>(block_size, (upper-base)/2+1));
                Word last = base + 2*(count-1);
                std::fill_n(product.begin(), count, Wide(1));
                for (unsigned i=0; i<count; ++i) cofactor[i] = base+2*i;
                for (unsigned p : primes) {
                    if (Word(p)*p > last) break;
                    unsigned delta = static_cast<unsigned>((p-base%p)%p);
                    if (delta & 1) delta += p;
                    const Wide p_cube = cube(p);
                    for (unsigned i=delta/2; i<count; i+=p) {
                        Wide factor = 1;
                        do {
                            cofactor[i] /= p;
                            factor = factor*p_cube + 1;
                        } while (cofactor[i]%p == 0);
                        product[i] *= factor;
                    }
                }
                for (unsigned i=0; i<count; ++i) {
                    Wide y = s*product[i];
                    if (cofactor[i] != 1) y *= cube(cofactor[i])+1;
                    if (bottom <= y && y < top) emit(power*(base+2*i), y);
                }
            }
        }
    }

    Word high_root;
    Wide bottom, top;
    std::vector<unsigned> primes;
};

// Allocate fixed pages. The first pass stores exactly one 128-bit value per
// input surviving the band test. Sorting uses one bucket of scratch space.
class Bucket {
    static constexpr std::size_t page_size = 2048;
    using Page = Wide[];
    std::vector<std::unique_ptr<Page>> pages;
    std::size_t length = 0;
public:
    void append(Wide value) {
        std::size_t slot = length % page_size;
        if (!slot) pages.emplace_back(new Wide[page_size]);
        pages.back()[slot] = value;
        ++length;
    }

    template<typename Observe>
    void scan(Observe observe) {
        if (!length) return;
        std::vector<Wide> sorted;
        sorted.reserve(length);
        for (std::size_t i=0; i<pages.size(); ++i) {
            const auto n = std::min(page_size, length-i*page_size);
            sorted.insert(sorted.end(), pages[i].get(), pages[i].get()+n);
            pages[i].reset();
        }
        pages.clear();
        std::sort(sorted.begin(), sorted.end());
        for (std::size_t i=0; i<length; ) {
            std::size_t end=i+1;
            while (end<length && sorted[end]==sorted[i]) ++end;
            if (end-i >= 2) observe(sorted[i],end-i);
            i=end;
        }
    }
};

int main(int argc, char** argv) {
    try {
        const bool pairs = argc==4 && std::string(argv[3])=="--pairs";
        if ((argc!=3 && !pairs)) throw std::invalid_argument("usage: audit lo hi [--pairs]");
        const Word lo = parse_root(argv[1]), hi = parse_root(argv[2]);
        if (hi<=lo || hi>largest_root || hi-lo>largest_width)
            throw std::invalid_argument("require 0 <= lo < hi <= 60000000000 and width <= 60000000");
        Band band(lo,hi);
        unsigned shift = 0;
        while (((band.top-band.bottom-1)>>shift)>=512) ++shift;
        std::array<Bucket,512> buckets;
        Word total=0, duplicate_groups=0;
        band.enumerate([&](Word,Wide y) {
            buckets[static_cast<unsigned>((y-band.bottom)>>shift)].append(y);
            ++total;
        });
        std::map<Wide,std::size_t> multiplicities;
        for (Bucket& bucket:buckets) bucket.scan([&](Wide y, std::size_t n) {
            ++duplicate_groups;
            if (pairs || n>=3) multiplicities.emplace(y,n);
        });
        std::map<Wide,std::vector<Word>> inputs;
        if (!multiplicities.empty()) band.enumerate([&](Word x,Wide y) {
            if (multiplicities.count(y)) inputs[y].push_back(x);
        });
        unsigned groups=0;
        for (auto [y,count]:multiplicities) {
            auto& xs=inputs[y]; std::sort(xs.begin(),xs.end());
            if (xs.size()!=count || std::adjacent_find(xs.begin(),xs.end())!=xs.end())
                throw std::logic_error("inconsistent inverse-image multiplicity");
            ++groups;
            std::cout<<"group "<<decimal(y);
            for (Word x:xs) std::cout<<' '<<x;
            std::cout<<'\n';
        }
        std::cout<<"band "<<lo<<' '<<hi<<" counted "<<total<<" pair_groups "<<duplicate_groups
                 <<(pairs?" reported_groups ":" triple_groups ")<<groups<<'\n';
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n'; return 2;
    }
}

