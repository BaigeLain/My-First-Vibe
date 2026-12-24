# 素数子集能避开一个指定偶数，同时通过多少种等差数列检验？

**反射筛中素因子个数的临界常数**  
研究稿 · 2026 年 12 月 24 日 · 未经独立审稿

## 摘要

对每个充分大的偶数 $`N`$，我们在 $`N`$ 以下的真素数中选出一个集合 $`A_N`$，它占全部素数的比例趋于 1，却满足 $`N\notin A_N+\mathbb P`$。只要求这两条性质很容易。本文研究附加的定量分布条件。给定一个素数区间 $`\mathcal B`$，要求每个入选素数 $`p`$ 都让 $`N-p`$ 含有 $`\mathcal B`$ 中的素因子。若模数在该区间内含有的不同素因子少于 $`r`$ 个，我们要求子集与按目标比例缩放的全部素数在这些模数上符合任意次对数节省的平均误差。对本文选取的区间，允许的最大阶数为 $`(2+o(1))\log\log N`$。上界允许任意选取子集，只需其目标比例至少为一半。下界同时给出更小模数范围内的线性相位估计。

核心是一个可单独阅读的极值问题。若 $`K`$ 服从均值 $`\lambda`$ 的泊松分布，要求 $`h(0)=1`$、$`|h|\le1`$，且 $`h`$ 与所有次数小于 $`r`$ 的多项式正交，则最小可行均值为 $`r/2+O(\sqrt{r\log r})`$。证明利用指数生成函数、两个重零点以及高斯加权整函数空间中的正交投影。文末给出二阶精确常数及可复核的数值证书。

**范围。** 临界常数 2 针对明确规定的整除条件与检验族。它不适用于所有避开指定偶数的方法。集合依赖 $`N`$，没有删去任何可能的哥德巴赫反例，也没有给出通常哥德巴赫问题的新例外集界。

## 1　定理与量词

全文用自然对数。记 $`\mathbb P`$ 为素数集，$`e(t)=\exp(2\pi i t)`$。令 $`N`$ 沿充分大的偶数趋于无穷，取

```math
 L=\log\log N,\quad Y=\exp(L^4),\quad
 Z=\exp\!\left(\frac{\log N}{L^3}\right),\quad
 \lambda=\log\frac{\log Z}{\log Y}=L-7\log L .
```

令 $`\mathcal B`$ 为 $`(Y,Z]`$ 中不整除 $`N`$ 的素数集，定义

```math
 k(m)=\#\{\ell\in\mathcal B:\ell\mid m\},\qquad
 \mathcal Q_r(Q)=\{q\le Q:k(q)<r\}.
```

这里 $`m`$ 为正整数，$`q`$ 为正模数。特别地，$`k`$ 不计重数。称 $`A\subset\mathbb P\cap[2,N)`$ 满足**整除条件**，若

```math
 p\in A\ \Longrightarrow\ k(N-p)\ge1. \tag{1}
```

为了排除 $`N-p`$ 恰为区间内一个素数的情形，构造时另要求 $`N-p>Z`$。上界证明不需要这条附加要求。

给定 $`1/2\le\rho<1`$，在素数上定义归一化偏差

```math
 u(p)=1-\mathbf1_A(p)/\rho,\qquad |u(p)|\le1.
```

设

```math
 E_r(Q;u)=\sum_{q\in\mathcal Q_r(Q)}
 \max_{a\bmod q}\sup_{I\subset[2,N)}
 \left|\sum_{\substack{p\in I\cap\mathbb P\\p\equiv a\bmod q}}
  (\log p)u(p)\right|.
```

$`I`$ 总为区间。若在内和再乘 $`e(\alpha p)`$，并在每个模数内对所有实数 $`\alpha`$ 取上确界，记为 $`E_r^{\rm lin}(Q;u)`$。我们用 $`O_*(N)`$ 表示对**每个固定** $`B>0`$ 都为 $`O_B(N/(\log N)^B)`$。$`O_*(1)`$ 类似，允许常数依赖固定的 $`\varepsilon`$。检验控制的是逐模取最大值再求和，不能把总误差当成每个模数的相对误差。

### 定理 1　真素数子集的分界

取 $`0<\varepsilon<1/4`$ 固定，$`Q=N^{1/2-\varepsilon}`$，$`Q'=N^{1/4-\varepsilon}`$。

**可行侧。** 对某个绝对常数 $`C`$，当

```math
 1\le r\le 2\lambda-C\sqrt{\lambda\log\lambda},
```

存在满足 (1) 的 $`A=A_N`$，使 $`N\notin A+\mathbb P`$，且取 $`\rho=1-L^{-2}`$ 时

```math
 E_r(Q;u)=O_*(N),\qquad E_r^{\rm lin}(Q';u)=O_*(N). \tag{2}
```

可取同一集合满足此范围的所有整数 $`r`$。从 $`q=1`$ 并用分部求和得到

```math
 \frac{\#A}{\pi(N)}=1-L^{-2}+O_*(1).
```

**不可行侧。** 令 $`d=\lceil\lambda+3\sqrt\lambda\rceil`$。对每个满足 (1) 的集合、每个 $`\rho\in[1/2,1)`$，只要 $`r\ge2d+1`$，就有

```math
 E_r(Q;u)\ \ge\ \tfrac12 N e^{-\lambda}5^{-2d}
 \ \ge\ N/(\log N)^5. \tag{3}
```

实际上只用 $`q`$ 为至多 $`2d`$ 个区间内素数的无重复乘积、$`a=N\bmod q`$ 和全集区间这部分测试就够了。空乘积也计入。

由于 $`\lambda\sim L`$，两个方向的首项系数同为 2。结论先固定 $`\varepsilon`$，再让 $`N`$ 增大。定理没有断言有限 $`N`$ 的精确最优整数，也不声称在所有模数上都获得了 (2)。

**覆盖率。** 取可行侧最大整数 $`r`$。任意 $`T\ge1`$ 满足

```math
 \frac1T\#\{q\le T:k(q)\ge r\}
 \le 2^{-r}\prod_{\ell\in\mathcal B}(1+1/\ell)
 \le(\log N)^{-(2\log2-1)+o(1)} .
```

这是把 $`2^{k(q)}`$ 展开成平方自由约数之和再计数的结果。故被排除模数的比例趋于零。少量被排除的模数仍可能承载重要偏差。对每个固定的素因子个数上限，所有不超过该上限的模数最终都在检验族中。

## 2　泊松正交问题

设 $`K\sim{\rm Pois}(t)`$，$`t>0`$。令 $`t_r`$ 为存在实序列 $`h`$ 满足下式的最小 $`t`$。

```math
 h(0)=1,\qquad |h(j)|\le1,\qquad
 \mathbb E[h(K)P(K)]=0\quad(\deg P<r). \tag{4}
```

若某个 $`t`$ 可行，更大的 $`t'`$ 也可行。给定总数 $`k`$，令 $`J\sim{\rm Bin}(k,t/t')`$，取 $`h'(k)=\mathbb E[h(J)]`$。泊松分拆后余量独立，故正交性保留。逐坐标取收敛子列并用泊松尾界即可验证闭性。又 $`e^{-t}\le1/2`$ 是必要条件。下文的构造及阶数嵌套保证各阶可行域非空。

### 定理 2　泊松阈值

对 $`r\to\infty`$，

```math
 \frac r2\le t_r\le\frac r2+O(\sqrt{r\log r}). \tag{5}
```

更具体地，充分大 $`r`$ 且 $`2t\ge r+20\sqrt{r\log r}+1`$ 时，可以做到

```math
 \sup_{j\ge1}|h(j)|\le r^{-4}.
 \tag{6}
```

**等价的整函数命题。** 在 $`F(z)=\sum_{j\ge0}a_j z^j/j!`$、$`a_0=1`$、实数 $`|a_j|\le1`$ 中，正实点 $`t`$ 处最大的可能零点重数 $`m(t)`$ 满足

```math
 2t-O(\sqrt{t\log t})\le m(t)\le2t.
```

因为 $`F^{(i)}(t)=e^t\mathbb E a_{K+i}`$，所以 $`m(t)\ge r`$ 等价于 (4) 可行。这里每个 $`t`$ 可选择不同的函数。本命题只依赖本节的证明，不使用任何素数分布估计。

### 2.1　多项式给出的必要条件

令 $`C_j(x)`$ 由

```math
 e^{tz}(1-z)^x=\sum_{j\ge0}C_j(x)z^j
```

定义。对两个变量的生成函数取乘积再取期望，得到 $`e^{tzw}`$，所以

```math
 \mathbb E C_i(K)C_j(K)=\mathbf1_{i=j}t^j/j!,
 \qquad C_j(0)=t^j/j!.
```

这是 Charlier 多项式的一种归一化。取

```math
 S_d=\sum_{j=0}^d t^j/j!,\qquad P_d(x)=S_d^{-1}\sum_{j=0}^d C_j(x).
```

于是 $`P_d(0)=1`$，$`\mathbb E P_d(K)^2=1/S_d`$。若 $`2d<r`$，(4) 推出

```math
 0=\mathbb E[h(K)P_d(K)^2]\ \ge\ 2e^{-t}-1/S_d. \tag{7}
```

取 $`d=\lceil t+3\sqrt t\rceil`$，由切比雪夫不等式 $`\Pr(K\le d)\ge8/9`$，与 (7) 矛盾。故 $`r\le 2t+O(\sqrt t+1)`$。

若 $`t`$ 对 $`r`$ 可行，取 $`b`$ 个独立的同分布泊松变量，给定其总和后对 $`b`$ 个 $`h`$ 的乘积取条件期望。总次数小于 $`br`$ 的单项式至少有一项次数小于 $`r`$，故 $`bt`$ 对 $`br`$ 可行。把刚证得的界应用于 $`br`$ 并除以 $`b`$，令 $`b\to\infty`$，得到 $`t\ge r/2`$。

### 2.2　两个重零点给出的充分条件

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

利用阶乘矩 $`\mathbb E[(K)_i h(K)]=t^i\mathbb E h(K+i)`$，其中 $`(x)_i=x(x-1)\cdots(x-i+1)`$，这恰为 (4)。定理 2 得证。

## 3　从泊松分布到素数剩余类

### 3.1　局部概率与截断

在局部模型中，每个素数 $`\ell`$ 上的剩余类在非零类中均匀分布，各素数独立。若已指定既约类 $`a\bmod q`$，则固定 $`q`$ 涉及的坐标，其余保持独立。记局部期望为 $`\mathbb E_{q,a}`$，无条件时记 $`\mathbb E_0`$。对 $`\ell\in\mathcal B`$，事件 $`p\equiv N\bmod\ell`$ 的无条件概率为 $`v_\ell=1/(\ell-1)`$，其出现总数记为 $`K_{\rm loc}`$。

由带有经典零点自由区误差的素数定理和分部求和，

```math
 \sum_{\ell\in\mathcal B} v_\ell=\lambda+O_*(1),\qquad
 \sum_{\ell\in\mathcal B}v_\ell^2\ll1/Y. \tag{8}
```

具体地，倒数和的端点误差为 $`O(\exp(-c\sqrt{\log Y}))`$（可缩小 $`c>0`$），删除整除 $`N`$ 的素数损失 $`O(\log N/Y)`$。两者均有任意对数节省。这就是选取 $`\log Y=L^4`$ 的原因之一。把独立伯努利变量逐个替换为同均值泊松变量，单项总变差为 $`O(v_\ell^2)`$。若 $`k(q)<r=O(L)`$，删去被固定的坐标使均值再改变至多 $`O(r/Y)`$。故对所有 $`|h|\le1`$，

```math
 \mathbb E_{q,a} h(K_{\rm loc})
  =\mathbb E h(K+s)+O_*(1),\quad
 K\sim{\rm Pois}(\lambda),\quad
 s=\#\{\ell\in\mathcal B:\ell\mid q,\ a\equiv N\bmod\ell\}. \tag{9}
```

这里 $`0\le s<r`$。两个均值不同的泊松变量可通过增加独立泊松变量来耦合。

写 $`M=\lfloor L^2\rfloor`$，$`D=Z^{M+1}=N^{o(1)}`$。任意 $`|h|\le1`$ 的函数可按命中素数的集合展开

```math
 h(k(m))=\sum_{\substack{d\mid m,\ d\mid\prod_{\ell\in\mathcal B}\ell\\
                   \omega(d)\le M}}
 c_{\omega(d)}+\mathcal R(m),\qquad
 c_j=\sum_{i=0}^j(-1)^{j-i}\binom ji h(i),\quad |c_j|\le2^j ,
```

其中 $`\omega(d)`$ 为不同素因子个数。若 $`s'=k(m)\le M`$，余项为零。否则 $`\binom{s'}j\le\binom{s'}{M+1}\binom{M+1}j`$（$`j\le M`$），所以

```math
 |\mathcal R(m)|\le (1+3^{M+1})\binom{k(m)}{M+1}. \tag{10}
```

以下给出贯穿证明的误差核算。若有 $`j`$ 个不同素数，每个至多指定两个剩余类，系数绝对值至多 $`C_0^j`$，其模数积为 $`d`$。在任何一个模 $`q`$ 的类中，每项的整数点数至多 $`N/[d,q]+1`$，其中 $`[d,q]`$ 为最小公倍数。利用

```math
 \sum_{q\le Q}\frac1{[d,q]}\le\frac{\tau(d)(1+\log Q)}d
```

（展开 $`(d,q)=\sum_{v\mid(d,q)}\varphi(v)`$），且平方自由 $`d`$ 满足 $`\tau(d)=2^j`$。当所用素数不超过 $`Z`$ 时，$`\sum_{\ell\le Z}1/\ell=O(L)`$。故第 $`j=M+1`$ 层按模数求和，计入 $`\log N`$ 权后误差至多

```math
 N(\log N)^{O(1)}\frac{(C_1 L)^{M+1}}{(M+1)!}
       + QN^{o(1)}=O_*(N). \tag{11}
```

取整项用了 $`d\le D`$ 和 $`C_0^{M+1}2^{M+1}=N^{o(1)}`$。对 $`j\le M`$ 全部取绝对值求和，则阶乘项合计至多 $`(\log N)^{O(1)}`$ 倍。相同论证适用于局部密度，$`1/[d,q]`$ 换作 $`1/\varphi([d,q])`$ 只增加对数损失。也适用于同时截断两个互不相交的素数区间，此时一边取尾层，另一边把 $`0`$ 至 $`M`$ 层取绝对值，模数积至多 $`D^2`$。估计中的 $`O(1)`$ 均不依赖 $`r`$。

### 3.2　无相位的转移

对每个 $`|h|\le1`$，在既约类上有

```math
 \sum_{\substack{p\in I\cap\mathbb P\\p\equiv a\bmod q}}
 (\log p)h(k(N-p))
 =\frac{|I|}{\varphi(q)}\mathbb E_{q,a}h(K_{\rm loc})+
 R_{q,a,I},\qquad
 \sum_{q\le Q}\max_{(a,q)=1}\sup_I|R_{q,a,I}|=O_*(N).
 \tag{12}
```

证明时先用 (10)–(11) 截断。每项增加条件 $`p\equiv N\bmod d`$。若兼容，中国剩余定理给出一个模 $`b=[q,d]`$ 的既约类，因为 $`(N,d)=1`$。对应主项恰为 $`|I|/\varphi(b)`$。同一 $`b`$ 的总系数绝对值不超过 $`\tau(b)^3`$，由 $`q,d\mid b`$ 和 $`2^{\omega(d)}\le\tau(b)`$ 得到。此时 $`b\le QD\le N^{1/2-\varepsilon/2}`$。对余项使用 Bombieri–Vinogradov 定理的区间版本 [1]。

这里及下文所用的加权步骤如下。若非负误差 $`\Delta(b)`$ 的总和为 $`O_*(N)`$，且 $`\Delta(b)\ll (N/b)(\log N)^{C_2}`$，那么

```math
 \sum_b\tau(b)^j\Delta(b)\le
 \left(\sum_b\Delta(b)\right)^{1/2}
 \left(\sum_b\tau(b)^{2j}\Delta(b)\right)^{1/2}=O_*(N)
```

对固定 $`j`$ 成立，因 $`\sum_{b\le N}\tau(b)^{2j}/b\ll_j(\log N)^{O_j(1)}`$，可由欧拉乘积直接得到。素数幂的替换在 $`b\le N^{1/2-\varepsilon/2}`$ 上用每模 $`O(\sqrt N\log^2 N)`$ 即够。非既约类只可能含整除 $`q`$ 的素数，总权重至多 $`\log q`$，故可另行吸收。

由 (4)、(9)、(12) 及 $`\sum_{q\le Q}1/\varphi(q)\ll\log N`$ 可得

```math
 E_r(Q;p\mapsto h(k(N-p)))=O_*(N). \tag{13}
```

此处记号 $`E_r`$ 延拓到任意有界输入，(4) 取 $`t=\lambda`$。到这一步为止不需要幂零序列估计。

### 3.3　带线性相位的转移

此节为 (2) 的加强项。使用 Shao–Teräväinen [2] 定理 1.3 在圆周一次相位上的特例。对所需的每个对数节省指数，存在固定 $`C_3`$，令 $`w=(\log N)^{C_3}`$，$`W=\prod_{\ell\le w}\ell`$。对 $`b\le N^{1/4-\varepsilon/2}`$ 的既约类 $`c\bmod b`$，在全长求和中，可把

```math
 \sum_{\substack{p<N\\p\equiv c\bmod b}}(\log p)e(\alpha p)
 \quad\text{换成}\quad
 \frac{bW}{\varphi(bW)}
 \sum_{\substack{1\le n<N\\n\equiv c\bmod b\\(n,W)=1}} e(\alpha n) .
 \tag{14}
```

误差先对 $`c,\alpha`$ 取最大再对 $`b`$ 求和，可获得预先指定的任意对数节省。一次相位由圆周上固定 Lipschitz 函数和一次轨道给出。端点与素数幂均可吸收。允许先增加节省指数以加入 $`\tau(b)^3`$，因为 $`bW/\varphi(bW)\ll(\log N)^{O(1)}`$，这里对数的幂可取与 $`C_3`$ 无关，隐常数可依赖它。区间在最后用离散傅里叶展开恢复，区间指标的归一化系数绝对值之和为 $`O(\log N)`$。

先对 $`h`$ 用 (10)，再对合并模数 $`b=[q,d]\le Q'D`$ 使用 (14)。因 $`w<Y`$ 且 $`d`$ 的所有素因子在 $`\mathcal B`$ 中，右侧的系数等于

```math
 \frac{qW}{\varphi(qW)}
 \prod_{\substack{\ell\mid d\\\ell\nmid q}}(1-1/\ell)^{-1}.
 \tag{15}
```

每项后面的乘积为 $`1+O(M/Y)`$，故可去掉，总代价由 (11) 后的全层绝对值界控制为 $`O_*(N)`$。再把 $`(n,W)=1`$ 的容斥截到 $`M`$ 阶。两段素数互不相交，(11) 仍适用。剩余表达式为每个 $`q,a`$ 上 $`N^{o(1)}`$ 个等差数列几何和的线性组合，每项系数为 $`N^{o(1)}`$，公差为 $`qv`$，其中 $`v\le D^2`$，$`(v,q)=1`$。来自 $`q`$ 内的条件若兼容已固定，否则该项为零。

写 $`n=a+qj`$，只需处理 $`\theta=q\alpha\bmod 1`$。以所有分母 $`s\le D^2`$ 的既约分数 $`c/s`$ 为中心作半径 $`N^{-1/2}`$ 的弧，弧互不相交。弧外各几何和为 $`O(N^{1/2})`$，因为 $`\|v\theta\|\ge N^{-1/2}`$。弧内写 $`\theta=c/s+\beta`$。若 $`s\nmid v`$，和为 $`O(D^2)`$。若 $`s\mid v`$，每个类上把慢相位换成积分除以 $`v`$，误差 $`O(1+(N/q)|\beta|)`$。上述误差按 $`q\le Q'`$ 求和为 $`O_*(N)`$。除单位相位外，主项是长度至多 $`N/q`$ 的积分乘一个局部傅里叶系数及 $`qW/\varphi(qW)`$。

为说明该系数，用均匀的整数剩余类模型，先固定 $`n\equiv a\bmod q`$，令 $`j=(n-a)/q`$ 在有关模数的最小公倍数下均匀分布。系数正是

```math
 \mathbb E\left[\mathbf1_{(n,W)=1}\,h(k(N-n)) e(cj/s)\right].
 \tag{16}
```

这是因为模 $`v`$ 的单类在频率 $`c/s`$ 的平均值当 $`s\nmid v`$ 为零，当 $`s\mid v`$ 为相位除以 $`v`$。由 (11) 的局部版本，恢复完整函数只花费可吸收的总误差。以下仅讨论既约类 $`a`$。

若 $`s`$ 含不在未固定坐标中的素因子，或含平方因子，则 (16) 为零。若 $`s`$ 含某个未固定的 $`\ell\in\mathcal B`$，固定其他坐标后，在该坐标上 $`h`$ 只有一个类可能取不同的值。非平凡局部相位使平均值绝对值至多 $`2/\ell`$。若 $`s`$ 只涉及小素数，则区间内未固定坐标独立于小素数条件和相位，命中概率为 $`1/\ell`$。它与 (9) 所用的 $`1/(\ell-1)`$ 之差求和为 $`O(1/Y)`$。故当 $`k(q)<r`$ 时，由 (4) 和 (9) 其平均值为 $`O_*(1)`$。三种情形均可在乘以 $`N/q`$ 及 (15) 的首项后求和。最后用区间展开，即得 (13) 的线性相位版本。

## 4　定理 1 的证明

### 4.1　形成真实子集

取可行侧最大整数 $`r`$，例如取 $`C=60`$。充分大时满足定理 2 的 (6)，且 $`r\sim2\lambda\sim2L`$。对每个 $`p<N`$ 独立地以概率

```math
 \rho(1-h(k(N-p)))
```

选入。$`k=0`$ 时概率为零，其他时候由 $`r^{-4}\le(1-\rho)/\rho`$ 知它在 $`[0,1]`$ 内。对 $`N-p\le Z`$ 者强制不选，至多改动 $`Z`$ 个位置，每个检验的总改动上界为 $`O(QZ\log N)=O_*(N)`$。此时 $`N-p`$ 必有严格小于自身的素因子，故没有任何入选素数与真素数之和为 $`N`$。

强制删除以前，$`u(p)`$ 的期望为 $`h(k(N-p))`$。对固定 $`q,a,I,\alpha`$，独立项的绝对值为 $`O(\log N)`$，数目至多 $`N/q+1`$。由 Hoeffding 不等式，实部和虚部分开，以足够大的绝对常数可同时获得偏差界

```math
 O((\log N)^{3/2}\sqrt{N/q+1}).
```

这里取所有整数端点、$`q\le Q`$ 的所有类及步长 $`N^{-3}`$ 的频率网格，测试总数为 $`N^{O(1)}`$，所以并集界成立。导数界 $`O(N^2\log N)`$ 补齐频率网格。求和代价为 $`O((\sqrt{NQ}+Q)(\log N)^{3/2})`$。因此至少有一个子集同时满足所需结论。所选子集只需满足这个固定的集中界，不依赖对数节省指数 $`B`$。结合第 3 节即得 (2)。

### 4.2　任何满足整除条件的子集都必须付出的代价

取 $`t=\lambda`$ 和定理 1 的 $`d`$。为避免次数增长带来的隐常数，记 $`S_j=\sum_{i=0}^j\lambda^i/i!`$。第 2.1 节给出

```math
 P_d(x)=\sum_{i=0}^d(-1)^i\frac{S_{d-i}}{S_d}\binom xi,\qquad
 P_d(x)^2=\sum_{j=0}^{2d}b_j\binom xj .
```

整数 $`k\ge0`$ 上 $`|P_d(k)|\le2^k`$，故由有限差分

```math
 |b_j|\le\sum_{k=0}^j\binom jk4^k=5^j. \tag{17}
```

次数 $`2d=O(L)`$，因而这是固定对数幂的损失。

需要验证

```math
 \sum_{p<N}(\log p)\,\mathbf1_{k(N-p)=0}=Ne^{-\lambda}+O_*(N),
 \qquad
 \sum_{p<N}(\log p)P_d(k(N-p))^2=N/S_d+O_*(N).
 \tag{18}
```

第一式由 (8)、(12) 取 $`q=1`$ 得到。第二式先按 (17) 展开。每个 $`\binom{k(N-p)}j`$ 是对无重复的 $`j`$ 个区间素数之积 $`v`$ 求和，条件 $`p\equiv N\bmod v`$，模数 $`v\le Z^{2d}=N^{o(1)}`$。每个 $`v`$ 仅出现一次，故 Bombieri–Vinogradov 加 (17) 可以用局部模型替换，误差 $`O_*(N)`$。

不能直接用总变差处理增长的多项式。为此在幂级数上取范数 $`\|\sum a_j z^j\|_{[5]}=\sum |a_j|5^j`$，它满足乘法次可乘性。局部二项矩与泊松二项矩的生成函数满足

```math
 \left\|\prod_{\ell\in\mathcal B}(1+v_\ell z)-e^{\lambda z}\right\|_{[5]}
 \ll e^{5\lambda+O(1)}
 \left(\left|\sum v_\ell-\lambda\right|+\sum v_\ell^2\right)=O_*(1).
```

把各因子依次换成 $`e^{v_\ell z}`$ 即得，因为每项替换在此范数下为 $`O(v_\ell^2)`$。结合 (17) 和 $`\mathbb E P_d(K)^2=1/S_d`$ 证明 (18)。

由 (1)，在 $`k(N-p)=0`$ 时 $`u(p)=1`$，其余位置 $`u(p)\ge-1`$。于是

```math
 \sum_{p<N}(\log p)u(p)P_d(k(N-p))^2
 \ge N(2e^{-\lambda}-1/S_d)+O_*(N)\ge\tfrac12Ne^{-\lambda},
```

因为 $`e^{-\lambda}S_d\ge8/9`$。另一方面，直接展开左边，所有模数 $`v`$ 都满足 $`k(v)\le2d<r`$，且 $`v\le Q`$。由 (17) 左边绝对值不超过 $`5^{2d}E_r(Q;u)`$。这样就得到 (3)，其中 $`1+2\log5<5`$。全程没有要求 $`A`$ 的取舍只依赖 $`k(N-p)`$。

## 5　二阶精确解与被迫出现的偏差

二阶情形适合直接手算。取 $`t_*`$ 为

```math
 (1-t_*/2)e^{t_*}=t_*,
 \qquad 1.289763656667<t_*<1.289763656668 .
 \tag{19}
```

左边减右边的导数为 $`(1-t)e^t/2-1<0`$（$`t\ge0`$），故根唯一。

**命题。** $`t_2=t_*`$。在临界点，可行序列唯一，并且

```math
 h(0)=1,\quad h(1)=-1,\quad
 h(2)=(2+t_*-e^{t_*})/t_*,\quad h(k)=1\quad(k\ge3).
```

于是 $`\mathbb E[(K)_2 h(K)]=t_*^2-2t_*+2>0`$。

**证明。** 若 $`h`$ 与常数和一次函数正交，则

```math
 0=e^t\mathbb E[(1-K/2)h(K)]
 \ge 1-\sum_{k\ge1}|1-k/2|\,t^k/k!
 =(1-t/2)e^t-t .
```

故 $`t\ge t_*`$。取等迫使 $`k=1`$ 时 $`h=-1`$，$`k\ge3`$ 时 $`h=1`$。由 $`\mathbb E Kh(K)=0`$ 唯一确定 $`h(2)`$，其值在 $`(-0.266,-0.265)`$ 内，代回即得所述二阶矩。若 $`t>t_*`$，泊松分拆保证仍可行。这里的 1.28976 是二阶问题所需的均值，与定理 1 的渐近比率 2 含义不同。

**固定宽度的算术解释。** 在本节改取 $`Z=Y^{\exp(t)}`$，$`t>0`$ 固定，保持 $`Y=\exp(L^4)`$。目标比例固定为 $`\rho=1/2`$。在整除条件下，$`r=2`$ 的 (2) 当且仅当 $`t\ge t_*`$ 才能实现。充分性由 (9)–(14) 和第 4.1 节得到，此时仅需 $`|h|\le1`$。必要性把上式的 $`(1-K/2)`$ 换为 $`1-k(N-p)/2`$，对素数取对数加权平均即可。具体地，$`k=0`$ 的质量及 $`|1-k/2|`$ 的均值可由 (12) 与一次矩得到，因 $`|1-k/2|=k/2-1+2\mathbf1_{k=0}+\mathbf1_{k=1}`$。带 $`u`$ 的常数和一次矩由 $`q=1`$ 和单素数模数的检验控制。

更强地，在临界点，任何满足这两阶低次检验（常数和一次矩）及 (1) 的选取都被迫满足

```math
 \frac1N\sum_{\substack{\ell_1,\ell_2\in\mathcal B\\\ell_1\ne\ell_2}}
 \ \sum_{\substack{p<N\\p\equiv N\bmod\ell_1\ell_2}}(\log p)u(p)
 \longrightarrow t_*^2-2t_*+2. \tag{20}
```

外层按有序对计数。这里低次检验仅需相应加权和为 $`o(N)`$。证明时，记每个 $`k`$ 层内 $`u`$ 的加权均值为 $`a_k`$，空层取零。任意子列可再抽出逐坐标收敛子列。层质量由 (12) 趋于泊松概率，前三阶矩由固定次数的约数展开收敛，故二阶矩尾部一致可控（$`k>R`$ 时 $`k^2\le k^3/R`$）。极限均值序列满足 (4) 且 $`a_0=1`$，唯一性迫使它等于上述 $`h`$。左边等于 $`(k)_2`$ 加权均值，故所有子列的极限相同。这说明二素数乘积在临界点合计揭示的偏差与选取细节无关。

## 6　与已有工作的关系和待核事项

- Alsetri–Shao [3] 研究固定素数子集在各既约类有密度时对几乎所有偶数的表示。本文集合随 $`N`$ 改变，目标为指定的一个偶数。二者的量词不同。
- Sai [4] 的未审稿预印本用随机权重消去支撑集内部指定配对，并保持很高的傅里叶和等差数列精度。本文强制一侧与全部素数都不能配对，采用无权集合及明确的额外整除条件。本文误差精度弱于该文相关的平方根量级估计。
- Ford–Maynard [5] 研究 Type I 和 Type II 条件下的筛法极值界。本文检验族按给定区间内模数的不同素因子个数划分。这里没有证明一般 Type II 估计。
- 有限阶独立和矩问题的多项式方法可参见 [6,7]，高斯加权整函数的重插值见 [8]。本文用双侧有界的有符号序列和固定原点值，对应的指数生成函数要求同时满足高阶零点及逐项系数上界。多项式对偶、Charlier 正交和整函数平移本身均为已有工具。

- Hadassi–Sodin [10] 也使用阶乘分母的整函数，研究固定函数的零点计数增长和系数的关系。第 2 节考察随目标点变化的函数在一个点上能够达到的最大重数。

**可供独立审阅的核心。** 可先单独审查定理 2 的常数和 (20) 的临界唯一性，再检查定理 1 的转移。若暂不采用 [2]，去掉线性相位的加强项，其余结论的证明不变。文献检索覆盖了上述几条路线，尚未确认本文的准确表述是否已有等价版本，也不能由检索结果推定可发表性。

### 参考资料

1. T. Tao, [The large sieve and the Bombieri–Vinogradov theorem](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/), Theorem 17 and Exercise 20.
2. X. Shao, J. Teräväinen, [The Bombieri–Vinogradov theorem for nilsequences](https://arxiv.org/abs/2006.05954), Theorem 1.3.
3. A. Alsetri, X. Shao, [Density versions of the binary Goldbach problem](https://arxiv.org/abs/2405.18576).
4. A. Sai, [Square-Root Barriers for Binary Prime Problems](https://www.preprints.org/manuscript/202612.0162), preprint, version 1.
5. K. Ford, J. Maynard, [On the theory of prime producing sieves](https://arxiv.org/abs/2407.14368).
6. I. Benjamini, O. Gurel-Gurevich, R. Peled, [On K-wise Independent Distributions and Boolean Functions](https://arxiv.org/abs/1201.3261).
7. R. Peled, A. Yadin, A. Yehudayoff, [The Maximal Probability that k-wise Independent Bits are All 1](https://arxiv.org/abs/0801.0059).
8. A. Borichev, A. Hartmann, K. Kellay, X. Massaneda, [Geometric conditions for multiple sampling and interpolation in the Fock space](https://arxiv.org/abs/1508.03932).
9. NIST DLMF, [Hahn Class, Generating Functions](https://dlmf.nist.gov/18.23).

10. L. Hadassi, M. Sodin, [Taylor coefficients and zeroes of entire functions of exponential type](https://arxiv.org/abs/2504.13104).

## 附录　核算范围

配套脚本 `Goldbach-Checks.cjs` 使用 Node.js 标准库。用有理数夹逼指数级数验证 (19) 的两个端点，再对二阶矩、投影所用的泊松尾界样例、(17) 的二项式展开及一个有限的素数整除统计进行交叉核算。脚本不验证无穷范围上的渐近定理。

在本次运行中，$`h(2)`$ 约为 $`-0.2652923378`$，二阶阶乘矩约为 $`1.0839629767`$。在 $`t=3`$、$`1\le d\le16`$ 的有限检查中，使用整数缩放后，(17) 及二次均值恒等式均精确成立。取 $`N=65536`$ 和演示区间 $`(3,67]`$，按是否命中直接选取 $`4312`$ 个素数，未出现目标配对。对该演示集合去掉对数权后，按素因子个数计数和按有序素数对枚举的两种带符号和均为 $`-5760`$。这个有限集合只用于检验双计数恒等式，未按临界参数或 (2) 选取，符号与 (20) 的渐近结论无关。
