# 立方晶体负泊松比的稀有取向

## 01　问题与结论

在同一立方单晶上随机选取拉伸方向 $n$ 和垂直测量方向 $m$。两轴构成的有序标架 $(n,m,n\times m)$ 服从 $SO(3)$ 的归一化 Haar 分布。研究的是独立单晶试验的符号频率，不涉及多晶载荷再分配。线弹性、小应变、自由侧面、均匀单轴应力。工程剪切柔度记为 $s_{44}$，稳定性要求 $s_{44},s_{11}-s_{12},s_{11}+2s_{12}$ 均为正。

令 $p_i=n_i m_i$，$D=\sum_i p_i^2$，$A=s_{11}-s_{12}-s_{44}/2$。单位拉应力下应变为
$$
\epsilon=s_{12} I+(s_{44}/2)nn^T+A\,{\rm diag}(n_i^2),\qquad
\nu=-\frac{s_{12}+AD}{n^T\epsilon n}.
$$
分母由正定性严格为正。对任意 $A<0$，令 $t=s_{12}/|A|$。本文证明当 $t\downarrow0$ 时
$$
P(t)=\Pr(\nu<0)=\Pr(D<t)
=\frac{\sqrt3}{\pi}\,t\log(1/t)+O(t).
$$
稳定实例为 $(s_{11},s_{12},s_{44})=(1,t,4-2t)$，$0<t<1/2$，采用共同柔度单位。对数为自然对数。若精确球面积分之比 $P/[t\log(1/t)]$ 有不同极限，或余项除以 $t$ 无界，即推翻结论。独立试验首次命中的平均次数为 $1/P$。当 $t=10^{-6}$，应使用附表的有限阈值概率，单用首项会低估命中率。

## 边界与对照

$\sum p_i=0$ 且 $\sum |p_i|\le1$，正负部分的和的绝对值各至多 $1/2$，故 $D\le1/2$。正交面对角线达到上界，晶轴加载给零。$t\le0$ 无命中，$t\ge1/2$ 几乎必然命中，等号处有限个最大点除外。若 $A=0$，符号仅由 $s_{12}$ 决定。若 $A>0$，条件变为 $D>-s_{12}/A$。固定晶轴加载且 $t>0$ 时百分之百命中，说明取向假设必需。

\newpage

# 02　两条证明

**交点坐标法。** 零点要求两列支撑不相交，至少一列为带符号晶轴，另一列在垂直圆上。两列都是晶轴时有 $6\times4=24$ 个交点。以 $(e_1,e_2)$ 为例，取 $x=n_3,y=m_3,u=(p_1-p_2)/2$，有精确恒等式
$$D=2u^2+3x^2y^2/2.$$
无穷小转动向量 $\omega$ 给出线性部分 $(-\omega_2,\omega_1,-\omega_3)$，故体积密度为 $(1+O(|x|+|y|+|u|))/(8\pi^2)$，归一化来自球面与垂直圆。对称性保证所有交点相同。固定小盒 $|x|,|y|,|u|<b$，置 $h=\sqrt{2t/3}$。当 $|x|\ge h/b$，截面是面积 $\pi t/(\sqrt3|x|)$ 的完整椭圆。较小的 $x$ 区间贡献 $O(t)$。积分得每盒未归一化体积 $\pi t\log(1/t)/\sqrt3+O(t)$。带 $|x|$ 权时对数消失，$|y|$ 同理，$|u|\le\sqrt{t/2}$，故密度误差仅 $O(t)$。余下零点如 $n=e_1,m_2m_3\ne0$，此处 $dp_2=m_2dn_2,dp_3=m_3dn_3$ 独立，有限张局部图给出 $O(t)$，远离零集由紧性排除。乘上 $24/(8\pi^2)$ 即得结论。

**全局积分法。** 第三行均匀分布于球面，折叠到 $x=|n_3|\ge y=|m_3|$。设 $s=\sqrt{1-x^2}$，$y=s\sin B$。剩余方位角均匀，平面投影的长度分别为 $s,\sqrt{1-y^2}$，故 $p_1-p_2$ 等于两长度之积乘以两方位角之和的余弦。于是
$$
P=\frac4\pi\int_0^1 dx\int_0^{B_*}\frac2\pi\arcsin\min(1,q)\,dB,\quad
q=\frac{\sqrt{2t-3x^2y^2}}{s\sqrt{1-y^2}},\quad
\sin B_*=\min(1,x/s,h/(xs)).
$$
在 $x<\sqrt h$ 时内积分为 $O(x\sqrt t)$，在 $s<8h$ 时外区宽度为 $O(t)$。其余区域换元 $v=xy/h$，$0\le v\le1$。此时 $y/s\le1/2,q\le1/2$（充分小的 $t$）。利用 $\int_0^1\sqrt{1-v^2}\,dv=\pi/4$ 得内积分
$$
\frac{t}{\sqrt3\,x s^2}\left[1+O\left(\frac{h^2}{x^2s^2}\right)\right].
$$
误差积分在两端分别受常数倍 $th^2\int_{\sqrt h}^{{1}/{2}}x^{-3}dx$ 和 $th^2\int_{8h}^1 s^{-3}ds$ 控制。主项原函数含 $\log(x/s)$，上下端相减给出 $\tfrac34\log(1/t)+O(1)$，与第一证明一致。

\newpage

# Rare auxetic orientations in cubic crystals

## 03　What does a random test detect?

Draw the ordered loading and transverse axes $n,m$ as the first two columns of a Haar rotation. We count independent tests on freely contracting cubic single crystals in homogeneous uniaxial tension. This probability does not predict the effective response of a bonded aggregate. Assume infinitesimal elasticity with engineering shear compliance and strictly positive $s_{44},s_{11}-s_{12},s_{11}+2s_{12}$.

Write $p_i=n_i m_i$, $D=\sum p_i^2$ and $A=s_{11}-s_{12}-s_{44}/2$. Applying the cubic compliance to unit stress $nn^T$ gives
$$
\epsilon=s_{12}I+(s_{44}/2)nn^T+A\,{\rm diag}(n_i^2),\qquad
\nu=-\frac{s_{12}+AD}{n^T\epsilon n}.
$$
Positive elastic energy makes the denominator positive. For every such material with $A<0$, write $t=s_{12}/|A|$. As $t\downarrow0$ we obtain
$$P(t)=\Pr(\nu<0)=\Pr(D<t)=\frac{\sqrt3}{\pi}t\log(1/t)+O(t).$$
The family $(1,t,4-2t)$ in common compliance units realizes this limit for $0<t<1/2$. A different limiting coefficient or an unbounded residual after subtracting the leading term and dividing by $t$ would falsify this claim. The mean number of independent trials to first detection is $1/P$. Convergence of the raw ratio is slow enough to matter in trial design.

Since $\sum p_i=0$ and $\sum|p_i|\le1$, each sign carries mass at most $1/2$, giving $D\le1/2$. Equality requires one entry of each sign and $|n_i|=|m_i|$ throughout, hence perpendicular face diagonals. For $t\le0$ detection is impossible and for $t\ge1/2$ it is almost sure. For $A=0$ only the sign of $s_{12}$ matters. For $A>0$ the event becomes $D>-s_{12}/A$. Fixing the load along a cube axis gives $D=0$ identically and destroys the rare-event law.

\newpage

# 04　Independent derivations

**Local geometry.** At zero the columns have disjoint supports. One is a signed axis and the other traces a circle. The circles cross at 24 ordered signed axis pairs. Near $(e_1,e_2)$ put $x=n_3,y=m_3,u=(p_1-p_2)/2$. Orthogonality gives exactly
$$D=2u^2+3x^2y^2/2.$$
An infinitesimal rotation gives $(-\omega_2,\omega_1,-\omega_3)$ in these coordinates. Thus Haar density is $(1+O(|x|+|y|+|u|))/(8\pi^2)$ by the sphere and tangent circle normalization. Symmetry covers all crossings. In a fixed small box of half-width $b$, put $h=\sqrt{2t/3}$. For $h/b\le|x|<b$ the full elliptical section has area $\pi t/(\sqrt3|x|)$. The remaining strip costs $O(t)$ by its width and $|u|\le\sqrt{t/2}$. Both signs together yield volume $\pi t\log(1/t)/\sqrt3+O(t)$. Weighting by $|x|$ removes the logarithm, as does $|y|$ by symmetry. The $u$ bound handles the last density error. At regular zeros such as $n=e_1,m_2m_3\ne0$, the differentials $m_jdn_j$ for $j=2,3$ are independent. Bounding both products by $\sqrt t$ costs $O(t)$ in each of finitely many charts by compactness. Away from these neighborhoods the minimum is positive. Multiplication by $24/(8\pi^2)$ proves the formula.

**Global integration.** Fold the uniform third row to $x=|n_3|\ge y=|m_3|$. Put $s=\sqrt{1-x^2}$ and $y=s\sin B$. The sphere area element on each sheet is $dx\,dB$. The projected lengths multiply to $s\sqrt{1-y^2}$ and $p_1-p_2$ equals this times the cosine of the sum of projected azimuths. A common uniform rotation makes that sum uniform modulo $2\pi$. Hence
$$
P=\frac4\pi\int_0^1 dx\int_0^{B_*}\frac2\pi\arcsin\min(1,q)\,dB,\quad
q=\frac{\sqrt{2t-3x^2y^2}}{s\sqrt{1-y^2}},\quad
\sin B_*=\min(1,x/s,h/(xs)).
$$
For $x<\sqrt h$ the inner integral is $O(x\sqrt t)$. The cap $s<8h$ has width $O(t)$ in $x$. Elsewhere $v=xy/h$ runs from zero to one, with $y/s,q\le1/2$ for small $t$. Expanding the arcsine and the Jacobian $h/(xs\sqrt{1-(y/s)^2})$ uniformly and integrating $\sqrt{1-v^2}$ gives
$$\frac{t}{\sqrt3\,x s^2}\left[1+O\left(\frac{h^2}{x^2s^2}\right)\right].$$
The integrated error is $O(t)$ by integrating $th^2 x^{-3}dx$ near zero and $th^2 s^{-3}ds$ near the pole. The primitive $\log(x/s)$ supplies $\tfrac34\log(1/t)+O(1)$ across the interval. This recovers the same coefficient without counting crossings.

\newpage

# 05　数值核验与查新 / Audit and prior work

![](tail.png){width=90%}

蓝线为 $P/(t\log(1/t))$，橙线为 $P/t$ 对 $\log(1/t)$ 的逐十倍差商。$t=10^{-6}$ 时积分值约为 $9.1561\times10^{-6}$，首项仅 $7.617\times10^{-6}$。差商收敛只是数值观察，不能从有界余项直接推出。未经纬度细分的求积漏掉极区，末端斜率约为 0.184。改用两端二分加密后为 0.551329。两档节点之差不是严格误差界。

Blue shows the raw ratio. Orange shows decade differences of $P/t$ divided by $\log 10$. The observed slope convergence does not follow from a bounded remainder alone. At $10^{-6}$ the integral predicts about 109,217 trials on average versus about 131,300 from the leading term. Unrefined quadrature missed the polar contribution. Dyadic latitude panels restored the predicted slope. Two-resolution comparisons are diagnostic only.

**文献对照 / Scope of the search**

1. [Baughman et al., Nature (1998)](https://www.nature.com/articles/32842) established directional auxetic criteria in cubic metals. 方向判据已有先例。
2. [Norris, Poisson's ratio in cubic materials](https://arxiv.org/abs/cond-mat/0603820) gives the directional invariant and extrema. 本文沿用该方向函数。
3. [V. V. Krasavin and A. V. Krasavin, Auxetic properties of cubic metal single crystals](https://www.krasavin.org/publications/pdfs/Auxetic%20properties%20of%20cubic%20metal%20single%20crystals.pdf) examines transverse angular ranges. 最接近的是允许角域研究。

The retrieved material did not establish this Haar tail coefficient. Priority remains open, especially under equivalent shear invariants or general sublevel volume theory. Suitable as an undergraduate analytical project with a numerical failure case. A publication claim would require wider indexing and an external proof review.

检索限于公开摘要及可读段落。未确认首创。适合作本科研究论文，建议答辩时独立重推球面归一化并解释极区漏算。未验证真实晶体参数路径、织构或测量噪声。
