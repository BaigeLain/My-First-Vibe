# 一个固定的稠密素数集可以漏掉哪些偶数？

**按模数素因子个数分层的分布估计、反射奇偶性与无穷多个例外**  
研究补稿 · 2026 年 12 月 24 日 · 候选定理，待独立审查

给定一个偶数，删去所有参与分解的素数，就能人为消除它的分解。更有意义的问题是，能否在所有尺度上使用同一个素数集，保持高精度的局部分布，在无穷多个本来有很多分解的目标上依然失败，甚至在这些目标上观察补数的素因子奇偶性也难以察觉？

本文给出从前稿的单目标构造到固定集合的推导。我们按被选素数的大小分段，先对候选目标求平均，再确定每段的取舍。最后写出一个系数绝对值至多 1 的约数和，检测到被省略的模数上的偏差。本文没有给出强哥德巴赫猜想的新例外集界。

## 1　固定集合的定理

固定 $`1/2<\delta<1`$ 和 $`0<\varepsilon<1/4`$。令 $`\mathbb P`$ 为素数集，$`\omega(q)`$ 为不同素因子数，$`\Omega(q)`$ 计重数，$`\lambda_L(m)=(-1)^{\Omega(m)}`$，$`\lambda_L(1)=1`$。令

```math
 L_x=\log\log x,\qquad
 R(x)=\left\lfloor2L_x-100\sqrt{L_x\log L_x}\right\rfloor,\qquad e(t)=\exp(2\pi i t).
```

以下考察充分大的 $`x`$。写 $`O_*(x)`$ 表示对每个固定 $`B>0`$ 均为 $`O_B(x/\log^B x)`$，常数允许依赖其他固定参数。记 $`u(p)=1-\mathbf1_A(p)/\delta`$。求和字母 $`p,\ell`$ 表示素数，$`I`$ 为区间。

**定理 A（候选）。** 存在一个固定的 $`A\subset\mathbb P`$ 和一个递增偶数列 $`N_j\to\infty`$，同时有以下结论。

**甲　所有大尺度上的分布。** 对所有充分大 $`x`$，

```math
 \sum_{\substack{q\le x^{1/2-\varepsilon}\\\omega(q)<R(x)}}
 \max_{a\bmod q}\sup_{I\subset[2,x]}
 \left|\sum_{\substack{p\in I\\p\equiv a\bmod q}}
 u(p)\log p\right|=O_*(x). \tag{1}
```

把模数上限换为 $`x^{1/4-\varepsilon}`$ 后，内和还可乘 $`e(\alpha p)`$，对每个模数再取 $`\sup_{\alpha\in\mathbb R}`$。故每个固定既约类中 $`A`$ 占素数的相对密度均为 $`\delta`$。检验族与 $`N_j`$ 无关。对上述两个上限 $`Q`$，被排除模数的比例都至多为

```math
 \frac1Q\#\{q\le Q:\omega(q)\ge R(x)\}
 \le 2^{-R(x)}\prod_{\ell\le Q}(1+1/\ell)
 \le(\log x)^{1-2\log2+o(1)} .
```

这里用了 $`2^{\omega(q)}`$ 等于平方自由约数个数。

**乙　漏掉的偶数已有大量表示。** 每个 $`N=N_j`$ 都满足

```math
 \#\{(p,p')\in\mathbb P^2:p+p'=N\}\gg \frac{N}{\log^2 N},
 \qquad N\notin A+\mathbb P . \tag{2}
```

尤其 $`N\notin A+A`$。另一方面，$`x`$ 以内不属于 $`A+A`$ 的偶数只有 $`O_*(x)`$ 个，见第 4.1 节。

**丙　补数的奇偶分组。** 对每个固定 $`H>0`$，在 $`N=N_j`$ 上，对 $`w(p)=1`$ 和 $`w(p)=\mathbf1_A(p)`$ 都有

```math
 \sum_{q\le(\log N)^H}\max_{a\bmod q}\sup_{I\subset[2,N)}
 \left|\sum_{\substack{p\in I\\p\equiv a\bmod q}}
 w(p)(\log p)\lambda_L(N-p)\right|=O_*(N). \tag{3}
```

结合 (1) 及 $`\mathbf1_{\Omega(m)\ {\rm even/odd}}=(1\pm\lambda_L(m))/2`$，两个分组各自保留相对于原样本的比例 $`\delta`$，误差按上述绝对和度量。这里 $`q\le\log^H N`$ 最终都满足 $`\omega(q)<R(N)`$，因为 $`\omega(q)!\le q`$。短区间或空类没有相对误差保证。

**丁　一个可检测的筛法偏差。** 可选 $`X_j`$ 为 二的幂，$`3X_j/2\le N_j<2X_j`$。令 $`X=X_j`$。存在实系数 $`|c_d|\le1`$，仅支持在平方自由的 $`d\le X^{o(1)}`$ 上，且

```math
 R(2X)\le\omega(d)\le 2\log\log X+O(\sqrt{\log\log X}),
```

满足

```math
 \left|\sum_{X\le p<5X/4}(\log p)u(p)
                   \sum_{d\mid N_j-p}c_d\right|
 \ge \frac{X}{(\log X)^5}. \tag{4}
```

即使模数很小，只测试其中素因子个数不足的部分，依然会漏掉这一偏差。

**量词说明。** $`\delta`$ 能预先选为任意接近 1 的固定值，取不同的 $`\delta`$ 允许换集合。在 (2) 下，若以常数 1 为中心要求 (1)，单看 $`q=1`$ 即有矛盾，因为每个表示的第一项都是一个不同的被删除素数，至少有 $`\gg N/\log^2 N`$ 个。仅要求相对密度趋于 1 则没有这一矛盾。

## 2　预备工具与局部选择

本节重述前稿所需的引理和误差。外部输入为经典素数分布估计、Shao–Teräväinen 定理 1.3 以及初等概率估计。若同时去掉 (1) 的线性相位加强项和第 4.1 节的例外数量推论，可省去第 2.4 节。

### 2.1　泊松消去引理

若 $`r`$ 充分大且 $`2t\ge r+20\sqrt{r\log r}+1`$，存在实序列 $`h`$ 满足

```math
 h(0)=1,\quad \sup_{k\ge1}|h(k)|\le r^{-4},\quad
 \mathbb E h(K+i)=0\ (0\le i<r),\qquad K\sim{\rm Pois}(t).
 \tag{5}
```

这里给出完整的投影估计。令

```math
 b=r+20\sqrt{r\log r}.
```

在整函数空间取范数

```math
 \|F\|_b^2=\frac b\pi\int_{\mathbb C}|F(z)|^2 e^{-b|z|^2}\,dA(z)
 =\sum_{j\ge0}|[z^j]F|^2\, j!/b^j,
```

其中 $`dA`$ 是平面面积元。等式由极坐标和角向正交得到。对 $`a=1,-1`$，变换

```math
 T_aF(z)=e^{baz-ba^2/2}F(z-a)
```

是酉变换，逆为 $`T_{-a}`$。令 $`V_a`$ 为次数小于 $`r`$ 的多项式经 $`T_a`$ 的像。函数正交于 $`V_a`$ 等价于它在 $`a`$ 有至少 $`r`$ 重零点，因为 $`T_{-a}F`$ 的前 $`r`$ 个系数必须为零。

记 $`\eta=\Pr({\rm Pois}(b)<r)`$。以下两点可以直接计算。

1. 常函数 1 在 $`V_a`$ 上的投影范数平方为 $`\eta`$。对 $`T_{-a}1`$ 展开指数即得。
2. $`V_a`$ 中每个单位向量在圆盘 $`|z-a|<1`$ 以外的加权平方积分至多为 $`\eta`$。平移回原点，角向积分消去交叉项。归一化单项式 $`z^j`$ 在单位圆盘外所占质量为 $`\int_b^\infty e^{-s}s^j/j!\,ds=e^{-b}\sum_{i=0}^j b^i/i!`$，其中 $`j<r`$。

两个开圆盘互不相交。在第一个圆盘及其补集上分别用 Cauchy–Schwarz，得

```math
 |\langle v_+,v_-\rangle|\le2\sqrt\eta\,\|v_+\|_b\|v_-\|_b,\quad v_\pm\in V_{\pm1}.
```

令 $`P`$ 为到 $`V_1+V_{-1}`$ 的正交投影。对 $`v=v_++v_-`$，有

```math
 |\langle1,v\rangle|^2\le2\eta(\|v_+\|_b^2+\|v_-\|_b^2),\qquad
 \|v\|_b^2\ge(1-2\sqrt\eta)(\|v_+\|_b^2+\|v_-\|_b^2).
```

故 $`\|P1\|_b^2\le2\eta/(1-2\sqrt\eta)`$。泊松 Chernoff 界给出
$`\eta\le\exp(-(b-r)^2/(2b))\le r^{-100}`$，最后一步对充分大 $`r`$ 成立。

令 $`G=(1-P1)/(1-(P1)(0))`$。因 $`|(P1)(0)|\le\|P1\|_b`$，分母趋于 1。由子空间在反射及复共轭下的不变性，$`G`$ 为实系数偶整函数。它满足 $`G(0)=1`$，在 $`\pm1`$ 有至少 $`r`$ 重零点，且 $`\|G-1\|_b\ll r^{-50}`$。

写 $`G(z)=\sum_{j\ge0}h(j)t^j z^{2j}/j!`$。对 $`j\ge1`$，

```math
 |h(j)|\ll r^{-50}\left(\frac b{2t}\right)^j
 \frac{2^j j!}{\sqrt{(2j)!}}
 \ll r^{-50}e^{-j/(b+1)}(j+1)^{1/4}\le r^{-4}.
```

第二步用了 $`2t\ge b+1`$ 及中心二项式估计，最后对 $`j`$ 取上确界只付出 $`O((b+1)^{1/4})`$。函数 $`H(w)=\sum h(j)t^jw^j/j!`$ 在 1 有至少 $`r`$ 重零点，因为 $`G(z)=H(z^2)`$ 且 $`z^2`$ 在 1 的导数非零。于是

```math
 H^{(i)}(1)=t^ie^t\,\mathbb E h(K+i)=0\quad(0\le i<r).
```

这就证明了 (5)。

### 2.2　按素数大小分段

设 $`T`$ 为充分大的 二的幂，$`P_T=[T,2T)`$，并记

```math
 L=L_T,\quad Y_T=\exp(L^4),\quad Z_T=\exp(\log T/L^3),\quad
 \mathcal B_T=\{\ell\text{ 素数}:Y_T<\ell\le Z_T\},\quad
 k_T(m)=\#\{\ell\in\mathcal B_T:\ell\mid m\}.
```

**区间不随目标改变**。置

```math
 r_T=\lfloor2L-80\sqrt{L\log L}\rfloor,\qquad
 t_T=\sum_{\ell\in\mathcal B_T}1/(\ell-1)=L-7\log L+o(1).
```

依 (5) 预先固定 $`h_T`$，对所有目标共用。要求目标 $`N`$ 满足

```math
 \sum_{\ell\in\mathcal B_T,\ \ell\mid N}1/\ell\le Y_T^{-1/2}. \tag{6}
```

此条件不限制 $`N/T`$。在 $`P_T`$ 内对每个素数独立地以概率

```math
 \delta(1-h_T(k_T(N-p))) \tag{7}
```

选取。负补数按绝对值定义整除。因 $`\delta<1`$ 固定，$`r_T^{-4}\le(1-\delta)/\delta`$ 最终成立。对 $`0<N-p\le Z_T`$ 强制不选，至多改动 $`Z_T`$ 个位置。每个入选的 $`p<N`$ 都使 $`N-p`$ 为合数。$`p=N`$ 不会出现，因为 $`N`$ 是大偶数。

**局部引理。** 在 $`P_T`$ 上，对 (7) 的未强制删除版本，$`u(p)`$ 的期望为 $`h_T(k_T(N-p))`$。将 (1) 的内和限制在这一段并用此期望替代 $`u`$，取 $`q\le T^{1/2-\varepsilon/2}`$、$`\omega(q)<r_T`$，左边为 $`O_*(T)`$。带线性相位时取 $`q\le T^{1/4-\varepsilon/2}`$，结论相同。常数均独立于满足 (6) 的目标。

### 2.3　局部引理的无相位部分

在数论转移中用 $`\mathcal B'_T=\{\ell\in\mathcal B_T:\ell\nmid N\}`$。对 $`p\ge T>Z_T`$，去掉这些整除 $`N`$ 的坐标不改变 $`k_T(N-p)`$。局部模型中对每个素数取独立均匀的非零类。给定既约类 $`a\bmod q`$ 后，固定 $`q`$ 涉及的坐标。其余 $`\ell\in\mathcal B'_T`$ 上，命中 $`p\equiv N\bmod\ell`$ 的概率为 $`1/(\ell-1)`$，未固定坐标总均值与 $`t_T`$ 相差 $`O(Y_T^{-1/2}+r_T/Y_T)`$。逐个用同均值泊松变量替换独立伯努利变量，总代价为 $`O(\sum_{\ell>Y_T}\ell^{-2})`$ 的总变差。两个泊松均值之差可用增加独立泊松变量耦合。因此命中数在总变差 $`O_*(1)`$ 内等于 $`K+s`$，其中 $`K\sim{\rm Pois}(t_T)`$，已固定的命中数 $`0\le s\le\omega(q)<r_T`$。由 (5)，条件期望为 $`O_*(1)`$。

为转移到真素数，取 $`M=\lfloor L^2\rfloor`$，$`D=Z_T^{M+1}=T^{o(1)}`$。任意 $`|h|\le1`$ 满足

```math
 h(s)=\sum_{i=0}^M b_i\binom si+\mathcal E,\quad
 b_i=\sum_{j=0}^i(-1)^{i-j}\binom ijh(j),\qquad
 |b_i|\le2^i,\quad |\mathcal E|\le(1+3^{M+1})\binom{s}{M+1}. \tag{8}
```

当 $`s\le M`$ 为二项反演，否则用 $`\binom si\le\binom{s}{M+1}\binom{M+1}i`$。展开为平方自由约数 $`d\mid N-p`$ 的计数，素因子来自 $`\mathcal B'_T`$。

在一个模 $`q`$ 的类中，兼容条件 $`p\equiv N\bmod d`$ 再指定一个模 $`[d,q]`$ 的类，其中方括号表示最小公倍数。整数点数至多 $`2T/[d,q]+1`$。由

```math
 \sum_{q\le Q}1/[d,q]\le\tau(d)(1+\log Q)/d
```

和 $`\tau(d)=2^{\omega(d)}`$（平方自由 $`d`$），(8) 的余项对模数求和后代价至多

```math
 T(\log T)^{O(1)}\frac{(C L)^{M+1}}{(M+1)!}+QT^{o(1)}=O_*(T). \tag{9}
```

截断部分取绝对值后只损失固定对数幂，因为各层的和由 $`\exp(CL)`$ 控制。局部主项中 $`1/[d,q]`$ 换成 $`1/\varphi([d,q])`$ 仍成立。这里 $`C`$ 为固定常数，$`\tau`$ 为约数函数。

对截断项用区间型 Bombieri–Vinogradov 定理 [1]。合并模数 $`v=[q,d]\le QD\le T^{1/2-\varepsilon/4}`$，每个 $`v`$ 的总系数绝对值至多 $`\tau(v)^3`$，因为 $`q,d\mid v`$。对误差 $`\Delta(v)`$ 用 Cauchy–Schwarz，结合 $`\Delta(v)\ll(T/v)\log^{O(1)}T`$ 及 $`\sum_{v\le T}\tau(v)^6/v\ll\log^{O(1)}T`$，加此权仍有任意次对数节省。主项正是区间长度除以 $`\varphi(q)`$ 再乘上述条件期望。非既约类只可能含整除 $`q`$ 的素数，另行吸收即可。以上还证明了对任意有界 $`h`$ 的局部期望转移公式，后面会用到 $`h=\mathbf1_{\{0\}}`$。

### 2.4　线性相位的加强项

用 [2] 定理 1.3 的圆周一次轨道特例。在 $`v\le T^{1/4-\varepsilon/4}`$ 的既约类 $`c\bmod v`$ 内，可将 $`n\le2T`$ 的 $`\Lambda(n)`$ 换成

```math
 \frac{vW}{\varphi(vW)}\mathbf1_{(n,W)=1},\qquad
 W=\prod_{\ell\le w}\ell,\quad w=(\log(2T))^{C_1},
```

误差乘 $`e(\alpha n)`$ 后先对 $`c,\alpha`$ 取最大，再对 $`v`$ 求和，可获所需对数节省，$`C_1`$ 依预定节省指数选取。高次素数幂每模 $`O(\sqrt T\log^2 T)`$ 足够。区间限制由离散傅里叶展开恢复，只损失 $`O(\log T)`$。先把 $`h`$ 展开并仅用 $`\mathcal B'_T`$，这样即使在完整区间上使用替换也无需处理 $`p\le Z_T`$ 的特殊情形，最后才恢复 $`P_T`$ 内的区间。仍可按上节加 $`\tau(v)^3`$ 权。

因 $`w<Y_T`$，$`v=[q,d]`$，归一化系数等于 $`qW/\varphi(qW)`$ 乘 $`1+O(M/Y_T)`$。用 (9) 后的绝对值界丢掉这一相对误差。再将 $`(n,W)=1`$ 的容斥截到 $`M`$ 阶，尾项仍由 (9) 控制，因为两段素数不相交，另一段各层取绝对值只损失固定对数幂，联合模数的额外因子至多 $`D^2`$。

写 $`n=a+qj`$，$`\theta=q\alpha\bmod1`$。每项是 $`j`$ 在某个模 $`v'\le D^2`$ 的类上的几何和。给每个分母 $`s\le D^2`$ 的既约分数 $`c/s`$ 画半径 $`T^{-1/2}`$ 的弧。弧互不相交，弧外各和为 $`O(T^{1/2})`$。弧内写 $`\theta=c/s+\beta`$，$`s\nmid v'`$ 时为 $`O(D^2)`$，$`s\mid v'`$ 时换成慢相位积分除以 $`v'`$ 乘固定相位，误差 $`O(1+T|\beta|/q)`$。每模的项数及系数均为 $`T^{o(1)}`$，故误差按给出的模数范围求和仍为 $`O_*(T)`$。

积分主项长度至多 $`2T/q`$。除归一化及单位相位外，其系数是固定 $`n\equiv a\bmod q`$ 时，令 $`j`$ 在相关模数公倍数下均匀分布的

```math
 \mathbb E\big[\mathbf1_{(n,W)=1}h_T(k'_T(N-n))e(cj/s)\big],
```

其中 $`k'_T`$ 只数 $`\mathcal B'_T`$ 内的因子。恢复完整函数的局部余项仍用 (9)。若 $`s`$ 含平方因子或涉及未使用的自由坐标，系数为零。若含某个未固定的 $`\ell\in\mathcal B'_T`$，在该坐标上 $`h_T`$ 只在一个类可能不同，故系数模至多 $`2/\ell`$。若只涉及 $`W`$ 中的自由坐标（含 $`s=1`$），未固定区间坐标与之独立，命中概率为 $`1/\ell`$，与原模型总差 $`O(1/Y_T)`$，由 (5)、(6) 仍得 $`O_*(1)`$。乘 $`2T/q`$ 及归一化再求和即得局部引理。

## 3　先选目标，再固定集合

### 3.1　奇偶统计的平均估计

取大二的幂 $`X`$，考虑 $`3X/2\le N<2X`$。对 $`\sqrt X\le T\le X`$ 的二的幂，定义

```math
 g_T(m)=\mathbf1_{1\le m\le2X}\lambda_L(m)h_T(k_T(m)).
```

这里刻意使用完整的 $`\mathcal B_T`$，所以函数不依赖待选的 $`N`$。有

```math
 \sup_\alpha\left|\sum_m g_T(m)e(\alpha m)\right|=O_*(X). \tag{10}
```

证明时用 (8)，尾项按 (9) 取 $`q=1`$，长度换成 $`2X`$。每个截断项写 $`m=dn`$，由完全积性 $`\lambda_L(dn)=\lambda_L(d)\lambda_L(n)`$。Davenport 一致指数和界给出内和 $`O_B((X/d)/\log^B X)`$，因 $`d\le T^{o(1)}`$。又 $`\sum_d2^{\omega(d)}/d\le\prod_{\ell\in\mathcal B_T}(1+2/\ell)\ll(\log X)^{O(1)}`$。这就证明 (10)。若采用莫比乌斯版本的 Davenport 界，可由 $`\lambda_L(n)=\sum_{b^2\mid n}\mu(n/b^2)`$ 转换，截取 $`b\le\log^{B+2}X`$，余项用绝对值。[2] 注记 1.8 中取模数 1 也给出所需莫比乌斯界。去掉 $`h_T`$ 时 (10) 同样成立。

固定 $`I\subset P_T`$、$`q,a`$，令 $`f(p)=\mathbf1_{p\in I,\ p\equiv a\bmod q}\log p`$，在合数等其余点取零。由 Parseval，

```math
 \sum_n|(f*g_T)(n)|^2\le\|\widehat g_T\|_\infty^2\sum_p|f(p)|^2
 \ll_D X^3/(\log X)^D
```

对每个固定 $`D`$ 成立，星号表示加法卷积。对任意预定正整数 $`J`$，同时取 $`q\le(\log(2X))^J`$ 的所有类、所有上述段及以 $`X/\log^{5J+10}X`$ 为间距的区间端点网格（另加入各段边界）。测试数为固定对数幂。用切比雪夫和并集界，选足够大的 $`D`$，除 $`o_J(X)`$ 个目标外，每项大小都不超过 $`X/\log^{4J+6}X`$。网格外每个端点平移只损失 $`O((X/\log^{5J+10}X+1)\log X)`$。因 $`g_T`$ 支持在正整数，这些卷积自动限制 $`p<N`$。

以上同时用于带 $`h_T`$ 及不带 $`h_T`$ 的和。由 (7)，对每个好目标，在尚未抽样时，(3) 的两种**期望内和**对所有区间都得到所需精度。这里对 $`O(\log X)`$ 段合并再求和到 $`(\log(2X))^J`$，余量足够。$`p<2\sqrt X`$ 的整段代价可直接用 $`O(\sqrt X\log X)`$ 每模估计。

### 3.2　递归选择

在足够大的二的幂 $`M_1`$ 以下任意固定取舍。第 $`j`$ 轮，已固定 $`p<M_j`$ 的全部决定。令 $`M=M_j`$，选取任意充分大的二的幂 $`X`$，使 $`X>M^4`$，并在 $`[3X/2,2X)`$ 中选择一个偶数 $`N`$，同时满足如下条件。

1. 对每个 $`p<M`$，$`N-p`$ 都不是素数。排除的目标至多为 $`\pi(M)\pi(2X)=o_M(X)`$，这里先固定 $`M`$ 再增大 $`X`$。
2. 对所有二的幂 $`M\le T\le X`$，条件 (6) 成立。在候选偶数中均匀取样，奇素数 $`\ell\le Z_T`$ 整除 $`N`$ 的概率至多 $`1/\ell+O(1/X)`$。因此 (6) 失败的概率按段求和至多为

```math
 O\left(\sum_{\substack{T\ge M\\T\ {\rm dyadic}}}Y_T^{-1/2}\right)
 +O\left(X^{-1}\log X\,Y_X^{1/2}\log\log X\right).
```

首项趋于零，因为 $`T=2^n`$ 时被加项为 $`\exp(-(\log(n\log2))^4/2)`$。可预先取 $`M_1`$ 使其小于 $`1/10`$。第二项随 $`X`$ 趋于零。
3. 第 3.1 节的好目标条件以 $`J=j`$ 成立。先固定 $`j`$ 再让 $`X`$ 足够大，排除 $`o_j(X)`$ 个目标。
4. 通常哥德巴赫加权表示数 $`\sum_{p+p'=N}(\log p)(\log p')\gg N`$。由经典几乎处处哥德巴赫公式 [3]，偶数的奇异级数有绝对正常数下界，删去高次素数幂代价 $`O(\sqrt X\log^2 X)`$，此条件也只排除 $`o(X)`$ 个目标。

故有共同合格者。取 $`N_j=N`$、$`X_j=X`$。对所有 $`M\le T\le X`$ 按 (7) 在整段上抽样，包括 $`p>N`$ 的部分。后者不会影响本轮的表示。取 $`M_{j+1}=2X`$，冻结本轮全部决定。因第一条，旧段不能补回新目标。新段中的每个已选 $`p<N`$ 也不能与素数配对。未来各段的素数大于 $`N`$。这证明 (2)，其中真表示数下界由第四条除以 $`\log^2 N`$ 得到。

### 3.3　同步抽样和全尺度估计

在每段 $`P_T`$ 内，对所有 $`q\le T^{1/2}`$ 的类、整数端点区间、步长 $`T^{-3}`$ 的相位网格做集中估计。另加入乘 $`\mathbf1_{p<N}\lambda_L(N-p)`$ 的无相位测试。独立项有界于 $`O(\log T)`$，每项测试中的点数不超过 $`T/q+1`$。由 Hoeffding 不等式、实虚部分开及并集界，存在一组取舍，使所有这些测试相对期望的误差同时为

```math
 O((\log T)^{3/2}\sqrt{T/q+1}).
```

测试总数只有 $`T^{O(1)}`$，导数界 $`O(T^2\log T)`$ 补齐网格。强制删除每模至多另付 $`O(Z_T\log T)`$。对 $`q\le T^{1/2}`$ 求和，总代价为 $`O(T^{3/4}\log^{3/2}T+T^{1/2+o(1)})`$。每段分别挑选一个成功结果即可，无需对无穷多段作概率并集。第 3.1 节所用大段上，固定 $`j`$ 后可让 $`X`$ 足够大，使这些误差合计小于 $`X/\log^{2j}X`$。小段直接用点数界。令 $`j`$ 增大，任意固定的 $`B,H`$ 最终被覆盖。这证明 (3)。

对任意充分大 $`x`$，所有 $`T<x^{1-\varepsilon}`$ 的段，无论内容如何，每模按区间点数估计再求和得到

```math
 O((x^{1-\varepsilon}\log x+x^{1/2})\log x)=O_*(x).
```

其余段 $`x^{1-\varepsilon}\le T\le x`$ 满足 $`L_T=L_x+O_\varepsilon(1)`$，故 $`R(x)\le r_T`$。对 $`\theta=1/2,1/4`$ 均有 $`x^{\theta-\varepsilon}\le T^{\theta-\varepsilon/2}`$。应用局部引理和上面的集中界，包括最末的不完整段，按二的幂求和即得 (1) 及其线性相位版本。不同阶段的目标无需相同。此处把小段贡献控制在绝对误差内，是从端点结论变成所有尺度结论的关键。

## 4　检测偏差与估计例外数量

设 $`X=X_j`$，$`N=N_j`$，$`I=[X,5X/4)`$，$`t=t_X`$，$`d_0=\lceil t+3\sqrt t\rceil`$。取 $`K\sim{\rm Pois}(t)`$ 及

```math
 e^{tz}(1-z)^x=\sum_{i\ge0}C_i(x)z^i,\qquad
 S_i=\sum_{v=0}^i t^v/v!,\qquad P(x)=S_{d_0}^{-1}\sum_{i=0}^{d_0} C_i(x).
```

两个生成函数相乘再对 $`K`$ 取期望得 $`e^{tzw}`$，故 $`P(0)=1`$ 且 $`\mathbb E P(K)^2=1/S_{d_0}`$。写

```math
 P(x)=\sum_{i=0}^{d_0}(-1)^i\frac{S_{d_0-i}}{S_{d_0}}\binom xi,\qquad
 P(x)^2=\sum_{i=0}^{2d_0}a_i\binom xi .
```

非负整数 $`k`$ 上 $`|P(k)|\le2^k`$，二项反演给出 $`|a_i|\le5^i`$。

令 $`k=k_X(N-p)`$。第 2.3 节给出 $`k=0`$ 的对数加权质量为 $`|I|e^{-t}+O_*(X)`$。另有

```math
 \sum_{p\in I}(\log p)P(k)^2=|I|/S_{d_0}+O_*(X).
```

后式须控制次数增长。展开二项式后，每个模数为 $`\mathcal B'_X`$ 内至多 $`2d_0`$ 个素数的乘积，至多 $`Z_X^{2d_0}=X^{o(1)}`$，只出现一次。由 Bombieri–Vinogradov 可换成局部模型，因 $`5^{2d_0}`$ 仅为固定对数幂。取系数范数 $`\|\sum b_i z^i\|_{[5]}=\sum|b_i|5^i`$。局部二项矩生成函数 $`\prod_{\ell\in\mathcal B'_X}(1+z/(\ell-1))`$ 与 $`e^{tz}`$ 在此范数下相差

```math
 O(e^{5t+O(1)}(Y_X^{-1/2}+1/Y_X))=O_*(1).
```

逐个将线性因子替换为对应指数因子，单项误差为 $`O(1/\ell^2)`$，再用 (6) 补足均值即可。由 $`|a_i|\le5^i`$ 得到所需转移。

每个 $`p\in I`$ 都小于 $`N`$，$`k=0`$ 时必有 $`u(p)=1`$，其余 $`u(p)\ge-1`$。因此

```math
 \sum_{p\in I}(\log p)u(p)P(k)^2
 \ge |I|(2e^{-t}-1/S_{d_0})+O_*(X)\gg Xe^{-t},
```

其中 $`\Pr(K\le d_0)=e^{-t}S_{d_0}\ge8/9`$。把 $`P(k)^2`$ 展开成约数和，全部系数除以 $`5^{2d_0}`$。对每个来自 $`\mathcal B'_X`$ 的平方自由 $`d`$，若 $`R(2X)\le\omega(d)\le2d_0`$，取 $`c_d=a_{\omega(d)}/5^{2d_0}`$，其余取零。删去的低阶部分由 (1) 在 $`x=2X`$ 处控制为 $`O_*(X)`$，因为每个 $`d`$ 只对应 $`p\equiv N\bmod d`$ 这一类。剩下的偏差至少为常数乘 $`Xe^{-t}5^{-2d_0}`$。由于 $`1+2\log5<5`$，得到 (4)。

### 4.1　例外可以无穷，但数量极少

令 $`f(n)=(\log n)\mathbf1_{\mathbb P}(n)`$、$`g(n)=f(n)\mathbf1_A(n)`$，均限制在 $`[2,x]`$，记 $`v=g-\delta f`$。由 (1) 的带相位部分取 $`q=1`$ 得 $`\|\widehat v\|_\infty=O_*(x)`$。由 $`g*g-\delta^2 f*f=v*(g+\delta f)`$，Parseval 给出

```math
 \sum_n |(g*g)(n)-\delta^2(f*f)(n)|^2
 \le \|\widehat v\|_\infty^2\sum_n |g(n)+\delta f(n)|^2
 \ll_D x^3/\log^D x
```

对每个固定 $`D`$ 成立。将 $`g*g`$ 换成 $`g*f`$、$`\delta^2`$ 换成 $`\delta`$ 也成立。在 $`[x/2,x]`$ 内由 [3] 除 $`O_*(x)`$ 个偶数外，$`(f*f)(n)\gg x`$。故两类和集在此段中均至多漏掉 $`O_*(x)`$ 个偶数。对 $`\sqrt{x}`$ 以上各二倍段在各自尺度求和，更小的数用平凡界，就得到乙中的数量断言。这个推论依赖带相位估计，单凭相对密度不推出这里的误差速度。

## 5　如何理解这三个联系

**密度型哥德巴赫。** Alsetri–Shao [4] 在每个既约类的相对密度下界严格超过一半时证明几乎所有偶数属于 $`A+A`$。本稿的同一个 $`A`$ 具有更强的部分模数平均控制，但仍可漏掉无穷多个偶数，甚至用 $`A+\mathbb P`$ 也补不回。两者可以同时成立。本稿不声称首次发现密度条件允许无穷多个例外，值得查新的部分是 (1)–(4) 的联合形式。

**奇偶障碍。** (3) 在选出的稀疏序列上控制对数幂模数的刘维尔函数加权和。它说明这种粗分组不足以辨认 $`\Omega=1`$。经典奇偶问题涉及筛权与素因子奇偶性的相关性 [5]。这里没有控制全部筛权、所有尺度的扭曲估计或全部目标，更没有证明突破奇偶障碍。

**筛法局限。** (4) 表明恰有一批小模数足以识别该构造，因而它不满足相应的完整约数和抵消要求。Ford–Maynard [6] 研究一般 Type I 和 Type II 信息下的最优筛界。本稿明确省略了部分 Type I 信息，也没有验证其 Type II 假设。常数 2 是本构造中被隐藏和暴露的阶数首项，不能解释为所有筛法的通用上限。

### 参考资料

1. T. Tao, [The large sieve and the Bombieri–Vinogradov theorem](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/).
2. X. Shao, J. Teräväinen, [The Bombieri–Vinogradov theorem for nilsequences](https://arxiv.org/abs/2006.05954), Theorem 1.3 and Remark 1.8.
3. T. Tao, [The Hardy–Littlewood circle method and Vinogradov’s theorem](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/), Exercise 34.
4. A. Alsetri, X. Shao, [Density versions of the binary Goldbach problem](https://arxiv.org/abs/2405.18576).
5. T. Tao, [The parity problem obstruction for the binary Goldbach problem with bounded error](https://terrytao.wordpress.com/2014/07/09/the-parity-problem-obstruction-for-the-binary-goldbach-problem-with-bounded-error/).
6. K. Ford, J. Maynard, [On the theory of prime producing sieves](https://arxiv.org/abs/2407.14368).
7. A. Borichev, A. Hartmann, K. Kellay, X. Massaneda, [Geometric conditions for multiple sampling and interpolation in the Fock space](https://arxiv.org/abs/1508.03932). 参见多重插值的相关背景，第 2.1 节只用直接投影计算。
