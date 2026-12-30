# Erdős 273 大素数尾部的独立上界

以下只处理 Pérez 断言中独立秩的期望，不能单独推出覆盖系不存在。记
$P(T_p\ge a)=\gamma_p p^{-a}$（整数 $a\ge1$），各素数独立，$1\le\gamma_p\le2$，
$\delta_p=1-1/\gamma_p$。默认小素数与分段参数见
[Pérez Note 8](https://github.com/sergiopereez/erdos-273/tree/main/notes/08)，
$\gamma_p=1$ 对 $p\le11$，$\gamma_p=2$ 对 $p>2^{26}$。
记

$$
X=\prod_{p\le11}p^{T_p},\qquad T=\prod_{13\le p<q}p^{T_p},\qquad
 Z_q=\sum_{a\ge1}q^{-a}\sum_{d\mid T}\#\{2\mid u\mid X:q^adu+1\in\mathbb P\}.
$$

这里 $2\mid u\mid X$ 表示正偶约数。目标量为
$\mathcal C(Q)=\sum_{q>Q,\ q\in\mathbb P}E\,\gamma_q(Z_q-\delta_q)_+$。

## 1. 固定低秩的轮筛与折扣

记 $D(X)=\#\{2\mid u\mid X\}=T_2\prod_{3\le p\le11}(T_p+1)$，
$ED=77/32$，且每个 11-光滑正整数 $x$ 的概率为 $16/(77x)$。
取 $W=1155$，$i\in(\mathbb Z/W)^\times$。当 $x\le10^{10}$ 时取

$$
Y_i(x)=\#\{2\mid u\mid x:(iu+1,W)=1\},
$$

当 $x>10^{10}$ 时只取 $Y_i(x)=D(x)$。
因为 $q>1001$，$d$ 的素因子皆大于 11，$q^ad\bmod W$ 必是单位，且所有素数候选都被保留。
设 $h=\delta_q(q-1)$。给定 $T$，对 $d\mid T$ 的均匀分布和 $a\ge1$ 的概率质量
$(q-1)q^{-a}$ 同时使用凸性，再对 $X$ 取期望，得

$$
E_X \gamma_q(Z_q-\delta_q)_+
 \le \frac{\gamma_q}{q-1}\max_i E_X(\tau(T)Y_i(X)-h)_+ .
$$

最后的最大值随 $\tau(T)$ 增大。故可用任意随机上界 $U$ 替换 $\tau(T)$，只需在适当耦合下 $U\ge\tau(T)$，且 $U$ 独立于 $X$。

对 $t\ge0$ 设

$$
g(t)=\min_i E_X [D(X)-(Y_i(X)-t)_+].
$$

这是非负、递增、凹的函数，因为括号内各项具有这些性质且凹函数逐点下确界仍凹。
因此上界可写成

$$
\frac{\gamma_q}{q-1}\left(\frac{77}{32}EU-E[U g(h/U)]\right).
$$

为给折扣 $g$ 取下界，只须在整数点上保留偶数 $x\le 10^{17}$，取权重
$\lfloor 10^{17}\cdot16/(77x)\rfloor/10^{17}$。中间线性插值，最大横坐标之后作常数延拓。低秩因子逐个作前缀和，即得每个 $x$ 的 $D(x)$ 和 $Y_i(x)$。
函数 discount 返回的数值以 $10^{-17}$ 为单位，最小横坐标与最大横坐标处分别得到
$96097413344694346$ 和 $240624999808404734$。存储使用有符号 64 位整数，权重与计数乘积之和不超过 $10^{17}\cdot77/32$。大 $x$ 的权重先把 $16\cdot10^{17}$ 除以 77 再除以 $x$，均向下取整。

## 2. 秩分布的显式控制

对 $13\le p\le1000$，采用

$$
T_p+1\le 2^{T_p\bmod2}3^{\lfloor T_p/2\rfloor}.
$$

此式从指数零和一出发，每次指数增加二即得。右端连乘记为 $U_0=2^a3^b$。
对每个 $p$，更新 $(a,b)$ 分布的普通母函数应乘以

$$
1-\gamma_p/p+\frac{\gamma_p(p-1)}{p^2}
 \frac{z+w/p}{1-w/p^2}
$$

其中 $z,w$ 分别标记 $a,b$。在 $z=2,w=3$ 的取值给出均值乘子。程序中所有分布系数取 $10^{-65}$ 的向下格点，均值向上取整。

对 $1000<p\le y$，分解
$T_p=G(1/p)+B((\gamma_p-1)/(p-1))$，其中 $G(c)$ 的尾概率为 $c^j$（$j\ge0$），$B(c)$ 是成功概率为 $c$ 的伯努利分布，两项独立。这一等式由直接计算尾概率验证。
以同参数 $G$ 替换 $B$ 会使变量随机增大。
令 $R=1000$，任取正整数 $M$ 满足

$$
M\ge R\sum_{1000<p\le y}\left(\frac1p+\frac{\gamma_p-1}{p-1}\right).
$$

则用 $M$ 个独立 $G(1/R)$ 的和 $S_M$ 可以随机上界所有这些秩之和。
事实上 $G(c)$ 的概率母函数对数为
$\sum_{j\ge1}c^j(z^j-1)/j$，即每个大小 $j$ 的跳跃次数独立，服从均值 $c^j/j$ 的泊松分布。因 $c\le1/R$，每个大小的总均值均不超过 $M R^{-j}/j$，逐个添加独立泊松变量即可耦合。

对任意 $1001<q\le y$，可取
$U=U_0 2^{S_M}$。于是
$EU=EU_0((R-1)/(R-2))^M$，
$P(S_M=0)=((R-1)/R)^M$，
$P(S_M=j)/P(S_M=j-1)=(M+j-1)/(Rj)$。
折扣项卷积后只保留 $a+S_M<62,\ b<28$ 的非负项即可，均值使用完整分布。
实际计算把素数分为 $(l,y]$ 若干组，每组 $\gamma_q$ 恒定，分母 $q-1$ 与阈值 $h$ 分别替换为 $l$ 和 $\delta_q l$。分组边界可任意选择。令 $B=2^{26}$，对 $p\le B$ 枚举素数，求 $M$ 时每项以 $10^{-18}$ 为单位向上取整。对 $B<p\le N=2^{39}$ 采用下节的精确计数，每个更小分组 $(x,x']$ 给括号内和式添加至多 $2(\pi(x')-\pi(x))/x$，同样向上取整。

## 3. 计数与无穷尾

在所有不超过 $\lfloor\sqrt N\rfloor$ 的整数及 $\lfloor N/i\rfloor$
（$1\le i\le\lfloor\sqrt N\rfloor$）上计算 $\pi(v)$。初值 $F(v)=v-1$。
处理素数 $p$ 时，对所有 $v\ge p^2$ 递减更新

$$
F(v)\gets F(v)-F(\lfloor v/p\rfloor)+F(p-1).
$$

这一步正好删除最小素因子为 $p$ 的合数，因其可写成 $pa$，其中
$a\ge p$ 未被前面素数筛除。所需下标在同一集合内，下标递减处理保证读取旧值。
$F(p)>F(p-1)$ 当且仅当此时的 $p$ 是素数。处理完所有 $p\le\sqrt N$ 即得结果。

记 $M_3(x)=E\big[T_2\prod_{3\le p\le x}(1+T_p)\big]^3$，此处表示三次方的期望。
初值 $M_3(3)=429/4$，每个新素数的乘子为

$$
1+\gamma_p\frac{7p^2-2p+1}{(p-1)^3}
$$

（将立方差对尾概率求和）。程序在 $p\le1000$ 用此式，余下至 $N$ 用
$((R-1)/(R-8))^M$。
若 $x=2^j N$，则 $(x,2x]$ 内每个素数均整除 $\binom{2x}{x}\le4^x$，素数个数至多 $2x/39$。
每个乘子不超过 $1+14.1/x$，因而
$M_3(2x)/M_3(x)\le \exp(28.2/39)<5/2$，最后一个不等式可用
$\log(5/2)\ge 2(5/2-1)/(5/2+1)=6/7$。
由 $Z_q\le D(X)\tau(T)/(q-1)$ 及 $2(z-1/2)_+\le32z^3/27$，得到

$$
\mathcal C(N)\le \frac{32}{27}\frac{2}{39}\frac{5}{2}\frac{8}{3}
 \frac{M_3(N)}{N^2}.
$$

这里 $8/3$ 是公比 $5/8$ 的几何级数和。

## 4. 复算

在支持 C++17 与 Python 3、NumPy 的环境中，运行

~~~sh
g++ -O3 -std=c++17 prime_prefix.cpp -o prime_prefix
./prime_prefix 39 > prime39.txt
python3 tail273.py --counts prime39.txt --cutoff 5002 --ratio 16
python3 tail273.py --counts prime39.txt --cutoff 100002 --ratio 32 --factor 1020
~~~

第一行 Python 命令对应 Note 8 原参数，给出
$\mathcal C(5002)\le0.0120881042858972$，其中
$\mathcal C(2^{26})\le0.0000003990906274$。
第二行把 $13\le p\le 101$ 处的 $\gamma_p$ 一律乘 $1.02$，其余保持原值，得
$\mathcal C(100002)\le0.0005967979347847$，其中
$\mathcal C(2^{26})\le0.0000004100319212$。
其余参数可用 --schedule 传入以 [起始素数或整数，分子，分母] 为行的 JSON 数组。
