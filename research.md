# The first value with three inverse images under the cubic divisor sum

For a positive integer $x$, let $\sigma_3(x)=\sum_{d\mid x} d^3$. Fred Schneider asks for the least $a(k)$ attained by precisely $k$ positive integers. His original puzzle gives $a(1)=1$ and $a(2)=7401260364550416$. Bas van Dorst exhibited a value $V=190592992522906181161863557566464$ with exactly three preimages. The puzzle editor independently verified the multiplicity and expressly left minimality open. [Original question](https://www.primepuzzles.net/puzzles/puzz_1080.htm) · [Editor's report, item 54](https://www.primepuzzles.net/puzzles/puzz_1288.htm) · [Van Dorst's construction](https://github.com/basvandorst/praime/blob/main/writeup/1080.md).

**Computational theorem.** The least positive integer represented exactly three times is
$$
a(3)=6806892590103792184352269913088=V/28.
$$
Its complete set of preimages is $\{17983498722,18202944242,18896550805\}$. In fact, every smaller integer has at most two preimages. The proof combines a construction using the two pairs already identified by Schneider and van Dorst with an exhaustive search over a finite interval. The calculation includes positive integers having no preimage by implication: any smaller counterexample would appear in a band as a value shared by at least three inputs.

## 1. Removing the shared prime

Take the two published equalities $\sigma_3(a)=\sigma_3(b)$ and $\sigma_3(c)=\sigma_3(d)$, where the factorizations are

| Letter | Integer | Prime factorization |
|---|---:|---|
| $a$ | 184926 | $2\cdot3\cdot7^2\cdot17\cdot37$ |
| $b$ | 194315 | $5\cdot11\cdot3533$ |
| $c$ | 291741 | $3\cdot31\cdot3137$ |
| $d$ | 295301 | $47\cdot61\cdot103$ |

Their respective common values are $7401260364550416$ and $25751423829890304$. Put $a'=a/3$, $c'=c/3$. The factors $3,a',c'$ are pairwise coprime. Also $b$ is coprime to $c'$ and $d$ is coprime to $a'$. Multiplicativity gives
$$
\sigma_3(3a'c')=\sigma_3(bc')=\sigma_3(a'd)
 =\frac{\sigma_3(a)\sigma_3(c)}{\sigma_3(3)}=\frac{V}{28}.
$$
This supplies three distinct inputs. The factor 28 is the divisor sum $1+3^3$.

## 2. Exact inversion at the target

Denote the proposed value by $Y$. For each prime power $p^e$ dividing an input with exact exponent $e$, the integer $1+p^3+\cdots+p^{3e}$ must divide $Y$. For $e=1$, enumerate $p+1$ among divisors of $Y$, test primality of $p$, then test $p^3+1\mid Y$. For $e\ge2$, one has $p^6<Y$ and can generate the increasing geometric sums for each prime up to $\lfloor Y^{1/6}\rfloor$. The factorization used is
$$
Y=2^{10}3^8 7^4 13^2 19^2 31^2\cdot37\cdot43\cdot79\cdot103\cdot523\cdot1063.
$$
These tests give 16 admissible prime powers. Enumerating products of their divisor sums in increasing order of distinct base primes leaves exactly the three inputs above. The standard-library Python verifier implements this calculation with unbounded integers. This part uses the same inversion principle as van Dorst's verification for $V$.

## 3. Why a finite search proves minimality

Put $H=18951763692$. The strict inequalities $(H-1)^3<Y<H^3$ can be checked directly. For each $x$ we have $x^3\le\sigma_3(x)$, so $x<H$ whenever $\sigma_3(x)<H^3$. Partition $[0,H^3)$ into 316 half-open bands $[L^3,U^3)$ by taking consecutive root endpoints $0,60000000,120000000,\ldots,H$, with the last interval shortened. Grouping by output ensures that the inputs for a given value always occur in the same band.

Write $x=b u$ uniquely with $b=2^i3^j$ and $\gcd(u,6)=1$. Using complementary divisors,
$$
1\le\frac{\sigma_3(u)}{u^3}=\sum_{d\mid u}d^{-3}<\frac{203}{200}.
$$
Indeed, retain $1,5,7,11,13$ explicitly. All remaining possible divisors are at least 17; bounding even the sum over *all* integers from 17 onward by $\int_{16}^\infty t^{-3}\,dt$ gives the asserted rational bound. For fixed $b<U$ and $S=\sigma_3(b)$ it suffices to examine coprime $u$ with
$$
200L^3/(203 S)\ \le\ u^3\ \le\ (U^3-1)/S .
$$
The lower inequality is deliberately inclusive. Each candidate's divisor sum is then tested against the exact half-open band. The cube-root estimates used to select sieve endpoints are corrected by exact integer comparisons in both directions.

The segmented sieve runs on the two residues $1,5\bmod 6$. Each prime $p$ up to the square root of the largest cofactor in the block is removed in full from its multiples. For an exponent $e$ the contribution is $1+p^3+\cdots+p^{3e}$. A cofactor greater than one after this step is prime. All divisor sums and interval arithmetic used here fit in unsigned 128-bit integers. For example the largest endpoint numerator is bounded by $203H^3$, and the generated candidate values are below $(203/200)H^3$.

## 4. Detecting triples and checking the result

The first implementation stores a deterministic 64-bit digest of each exact output in its band. If three inputs have the same output, their digests coincide. All digests of multiplicity at least three are retained, the band is replayed, and the full 128-bit values and inputs of these candidates are compared. Digest collisions can only add work. No assumption about their probability is used.

The second implementation writes $x=2^v m$ with $m$ odd and uses $\sigma_3(m)/m^3<53/50$. It sieves ordinary odd cofactors, computes endpoints by integer binary search and sorts the **complete 128-bit outputs**. Repeated outputs and their multiplicities are obtained by scanning these sorted subintervals. The independent implementation and its proof of coverage are included. [Audit details](audit-method.md).

| Quantity | Exhaustive result |
|---|---:|
| Contiguous output bands | 316 |
| Positive inputs whose output is below $H^3$ | 18,475,998,363 |
| Bands containing a value with at least three preimages | 1 |
| Such values in the entire search | 1 |
| Preimages of that value | 3 |

The single group occurs in the final band ($L=18900000000$). That band has 50,464,300 accepted inputs. Its sole triple is $Y$ with precisely the three inputs already found by inversion. Together with the coverage argument, the absence of any other group proves the theorem. This is an unrefereed computer-assisted result for the third term of Schneider's problem. Higher terms are separate questions.

## 5. Reproduction

Run the following commands from the repository root with Python 3.11+ and a C++17 compiler supporting unsigned 128-bit integers. Each full search streams through all 316 bands. A single worker requires roughly one GiB for the independent search. Additional workers may be used with sufficient memory. The committed manifests record one row for each band and all genuine triple groups.

~~~sh
python3 verify.py
c++ -O3 -std=c++17 band.cpp -o /tmp/sigma-band
c++ -O3 -std=c++17 audit.cpp -o /tmp/sigma-audit
python3 run_bands.py /tmp/sigma-band primary --workers 1
python3 run_bands.py /tmp/sigma-audit independent --workers 1
python3 verify.py --compare primary independent
~~~

[Band results](results/bands.csv) · [Complete group](results/groups.csv) · [Verification runs](https://github.com/retortpasta/sigma3-triple-preimages/actions).

