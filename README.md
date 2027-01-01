# Cubic10 | 立方单晶负泊松比的取向概率

Read cubic.pdf (中文 1–2, English 3–4, audit 5). Source cubic.md → cubic.tex → cubic.pdf. In the extracted cubic10 directory run

    sha256sum -c SHA256SUMS
    bash build.sh

For calculation alone run OPENBLAS_NUM_THREADS=1 python verify.py. Full rebuild overwrites generated files. Python 3.12, NumPy, SciPy, Matplotlib, Pandoc, Tectonic with cached packages or package access, Latin Modern Roman and Noto Serif CJK SC. PDF metadata may vary.

先验哈希，再运行脚本。tail.csv 依次给出阈值负常用对数、160 与 480 阶分段高斯积分、后者除以阈值、再除以自然对数、相邻十倍差商（首行零占位）。tail.png 为图，exact.txt 首行记录非零整四元数组数、零值数和上界命中数，其余为浮点对照。样本含重复旋转，不代表均匀分布。

## Proof audit / 自审

The local proof uses a unit determinant only at the crossing. Its density correction is integrable after weighting. The global proof instead uses a uniform row and a free azimuth. Its log contributions come from x near zero and x near one in ratio 1 to 2. Omitting the latter explains the failed unrefined slope. Both use orthogonality. This is an internal cross-check without outside review.

精确算法直接收缩应力应变，工程剪切项含两个对称分量。6560 组有理旋转不可能命中含无理分量的面对角线，另用有理乘积 ±1/2 核验。随机对照用 40 万个 Haar 旋转，均值理论值 1/5 来自给定 n 时 m_i 平方均值 (1-n_i²)/2 及球面四次矩 1/5。随机法只核对较大阈值。

Search terms included cubic crystals, auxetic fraction, Euler angles, degree of auxeticity and Norris extrema. Links and comparison on page 5. 未穷尽数据库。下一步可检索旋转剪切模量的分布并求有限项常数。
