# Independent exact-value audit

Compile `audit.cpp` with `c++ -std=c++17 -O3 audit.cpp -o audit`. The command `./audit lo hi` counts all positive integer inputs $n$ for which $\mathrm{lo}^3\le\sigma_3(n)<\mathrm{hi}^3$. It prints every exact value attained by at least three positive integers, together with its complete inverse image. Appending `--pairs` also prints all double occurrences. The supported range is $0\le\mathrm{lo}<\mathrm{hi}\le60\,000\,000\,000$ with $\mathrm{hi}-\mathrm{lo}\le60\,000\,000$. A value on a common boundary belongs to the higher band.

## Coverage

Write $n=2^v m$ with $m$ odd and $s_v=1+8+\cdots+8^v$. Then $\sigma_3(n)=s_v\sigma_3(m)$ by multiplicativity. Also

$$
1\le\frac{\sigma_3(m)}{m^3}
=\sum_{d\mid m}\frac{1}{d^3}
\le\sum_{j\ge0}\frac{1}{(2j+1)^3}
<1+\frac{1}{27}+\frac{1}{125}+\frac{1}{2}\int_5^\infty x^{-3}\,dx
<\frac{53}{50}.
$$

Consequently every contributing odd $m$ lies in the interval

$$
\frac{50\,\mathrm{lo}^3}{53s_v}<m^3
\quad\text{and}\quad
m^3\le\frac{\mathrm{hi}^3-1}{s_v}.
$$

The integral estimate follows by bounding $7^{-3},9^{-3},\ldots$ by integrals over $[5,7],[7,9],\ldots$ of the decreasing function $x^{-3}/2$. Binary search and integer division give the inclusive indices without floating-point rounding. Since $n^3\le\sigma_3(n)<\mathrm{hi}^3$, it suffices to take $2^v<\mathrm{hi}$. The pair $(v,m)$ is unique for each input.

## Enumeration and recovery

Trial-divide blocks of consecutive odd integers by sieving the odd multiples of each prime up to the square root of the final odd element in the block. Remove the full prime power from the cofactor and accumulate the exact geometric sum, computing its successive terms by $f\gets p^3 f+1$, starting at one. Any cofactor left over after the sieve is one or a prime. Test the exact value $s_v\sigma_3(m)$ against both band endpoints.

The program stores the entire 128-bit value of every surviving input. Bits of the offset from $\mathrm{lo}^3$ divide the band into at most 512 disjoint subintervals. Values are stored on fixed pages, and each subinterval is sorted independently. A single linear pass over its sorted values gives every exact multiplicity. A final replay of the factor sieve collects the inputs for each reported value. Their counts are checked against the first pass and each input list is checked for repetition. The normal output uses the same band and group lines as the full-run driver, with the label `pair_groups` for the number of actual repeated values.

All stored values and quantities in the integer searches fit in unsigned 128-bit arithmetic. In particular $53s_v<61\,\mathrm{hi}^3$, the tested values are below $(53/50)\mathrm{hi}^3$, and the lower-bound numerator is at most $50\,\mathrm{hi}^3$. Roots, odd cofactors and input coordinates fit in unsigned 64-bit arithmetic. Peak storage is roughly 16 bytes per input passing the exact band test, plus page slack and temporary space for one sorted subinterval.

The independent check through cube root 250,000 built $\sigma_3$ by adding $d^3$ at every positive multiple of $d$. It compared the total number of inputs, all repeated values and their full inverse images for nine bands including empty and singleton ranges and shared endpoints.

## Full replay and published tables

The [band manifest](results/bands.csv) records each half-open interval and its input total, number of repeated primary digest keys, number of repeated exact values, and count of groups of multiplicity at least three. The [group table](results/groups.csv) contains the complete inverse images for every reported value. The two repeat columns preserve what each implementation measures.

Run `python3 -I -B verify.py` to validate coverage, independently recompute the inverse image of the proposed minimum, and compare the two native programs to direct divisor addition on small ranges. Run `python3 -I -B verify.py --full` for a full two-program replay. For parallel runs, integers 0 through 15 supplied as `--shard I --shards 16 --full` partition the 316 bands by their zero-based index modulo 16. The GitHub workflow named “Full sigma3 minimum audit” uses this partition. Each shard compiles the programs and compares its rows and complete reported inverse images against the published tables. The small tests use Python 3 and the native programs require a C++17 compiler with unsigned 128-bit integer support.

Complete saved result directories can be checked with `python3 -I -B verify.py --compare PRIMARY_DIR AUDIT_DIR`; the `--write-manifest PRIMARY_DIR AUDIT_DIR` mode reconstructs the two CSV files after checking coverage and comparing all band results. Driver invocations of the form `python3 -I -B run_bands.py EXECUTABLE OUTPUT_DIRECTORY` produce those native result directories. Enough RAM for roughly one gigabyte per concurrent worker is recommended.
