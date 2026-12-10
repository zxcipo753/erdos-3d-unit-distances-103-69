# Unit distances and rich spheres in three dimensions

Peiwei Wu and Qian Peng (corresponding author, qianpeng@student.unimelb.edu.au). Preprint 1.0.0, December 10, 2026.

**Theorem A.** For every $\varepsilon>0$, any $n$ points in Euclidean three-space span $O_\varepsilon(n^{103/69+\varepsilon})$ unordered unit distances. The saving below $3/2$ increases from $1/394$ to $1/138$. The proof uses the corrected spatial circle cutting and is independent of the rich-sphere estimate. [Zahl’s paper](https://arxiv.org/abs/1706.05118v3) and [Sharir–Zahl’s erratum](https://doi.org/10.1093/imrn/rnab119).

**Theorems B and C.** For $m$ points, $k\ge3$ and $s\ge2$, let $K$ count distinct spheres containing at least $k$ points and at most $k/s$ points on any circle. Then

$$
K\ll_\varepsilon m^\varepsilon
\left(\frac{m^4}{k^{11/2}}+\frac{m^2}{sk^2}+\frac{m}{k}\right).
$$

The estimate also holds for $s\ge s_*>1$ with a constant depending on $s_*$. At $s=1$ a single circle can support arbitrarily many spheres. Proposition 2.1 permits assigned subsets when $k$ and $s$ exceed a sufficiently large multiple of $\log(2m)$. Section 3 attains order $m^2/(sk^2)$ on parallel layers and explains the parameter restriction in a comparison with the rich-sphere formula in Theorem 2.5 of Zahl’s cited preprint.

## Build and verify

Run from the repository root with Tectonic and Python 3.8 or later. The fixed build timestamp reproduces the release PDF with Tectonic 0.17.0 and the same TeX bundle.

```sh
export SOURCE_DATE_EPOCH=1796860800
tectonic manuscript/erdos_3d_unit_distances_103_69.tex
PYTHONHASHSEED=0 python3 -B scripts/verify.py
```

The standard-library verifier checks the rational exponent table and its affine dual certificate, the cell and tree estimates, the survivor inequalities, and the polynomial sharpness gaps. In the layered example it checks section radii for all 20,100 spheres. On 20 specified spheres it tests all 21,600 points for membership and enumerates all 816 triples per sphere using exact coplanarity determinants. The geometric arguments for general configurations are in the manuscript.

Run `shasum -a 256 -c SHA256SUMS.txt` on the distributed files to check their byte digests.

## Files

| Path | Contents |
| --- | --- |
| [manuscript/erdos_3d_unit_distances_103_69.pdf](manuscript/erdos_3d_unit_distances_103_69.pdf) | Typeset preprint |
| [manuscript/erdos_3d_unit_distances_103_69.tex](manuscript/erdos_3d_unit_distances_103_69.tex) | Self-contained LaTeX source and bibliography |
| [scripts/verify.py](scripts/verify.py) | Exact arithmetic and finite-configuration checks |
| [verification/summary.json](verification/summary.json) | Deterministic check results and sample parameters |
| [CITATION.cff](CITATION.cff), [.zenodo.json](.zenodo.json) | Citation and deposit metadata |
| [LICENSE](LICENSE) | Creative Commons Attribution 4.0 International |
| [SHA256SUMS.txt](SHA256SUMS.txt) | SHA-256 release digests |
| [README.md](README.md) | Overview and commands |
