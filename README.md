# The first triple value of the cubic divisor sum

**Yusuke Saito** · 11 December 2026 · AI-assisted with OpenAI Codex · Unrefereed

[Paper (PDF)](paper/main.pdf) · [Proof and sources](research.md) · [LaTeX](paper/main.tex) · [Verification runs](https://github.com/retortpasta/sigma3-triple-preimages/actions) · [Research index](https://github.com/retortpasta/integer-sequence-proofs/blob/main/SEVEN.md)

## 約数の立方和がちょうど3回現れる最小値

最小値は 6806892590103792184352269913088 で、既報の上界のちょうど 1/28 です。316区間を全列挙して、これより小さい値に3つ以上の逆像がないことを確認しました。

The least output of the cubic divisor sum with exactly three positive preimages is **6806892590103792184352269913088**. Its inverse image is **{17983498722, 18202944242, 18896550805}**. The first complete search used a digest to locate candidates and exact arithmetic to verify each one. A separately implemented search sorted the full 128-bit outputs in every band.

[Original question](https://www.primepuzzles.net/puzzles/puzz_1080.htm) · [Previously published upper bound](https://www.primepuzzles.net/puzzles/puzz_1288.htm) · [Band results](results/bands.csv) · [Full inverse image](results/groups.csv)

## Reproduction

Run from the repository root with Python 3.11 or later. The full computations and compiler requirements are described in [the research note](research.md).

```sh
python3 -I -B verify.py
```

For the exhaustive verification of all 316 bands with both C++17 programs, use the following command. A single shard uses about one GiB of memory. The full audit workflow divides the job into 16 disjoint shards.

~~~sh
python3 -I -B verify.py --full
~~~

Rebuild the paper from the repository root with XeLaTeX and the Latin Modern fonts.

```sh
xelatex -output-directory=paper paper/main.tex
xelatex -output-directory=paper paper/main.tex
```
