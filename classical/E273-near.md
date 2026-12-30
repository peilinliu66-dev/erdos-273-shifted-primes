# Erdős 273 从 5003 起的秩积分估计

这是覆盖问题中的一项独立数值估计。记号沿用 [Pérez 的 Note 7、8 和 14](https://github.com/sergiopereez/erdos-273/tree/main/notes)。Pérez 已使用逐幂、逐约数拆分，固定小素数轮筛，截断节省量的二阶矩，乘法群的 Fourier 变换及按大素数分段。这里重新计算大素数区间，不把 Pérez 的任何数值扣除额作为输入。用随机的二进约数计数上界、分段右端增广、两套独立的下测度和按小秩分配的余项，避免了前面各轮筛法的逐次核销。下面的估计仅用于高素数部分，单独不能解决原题。

## 1. 秩、分段和二进权重

任取质量参数 $1\le\gamma_p\le 2$，令 $\delta_p=1-1/\gamma_p$，在 $p\le11$ 取 $\gamma_p=1$。各 $T_p$ 相互独立，且 $P(T_p\ge e)=\gamma_p p^{-e}$ 对整数 $e\ge 1$ 成立。设

$$
X=\prod_{p\le11}p^{T_p},\qquad T_{<q}=\prod_{13\le p<q}p^{T_p},\qquad
 Z_q=\sum_{a\ge1}q^{-a}\sum_{d\mid T_{<q}}\#\{2\mid u\mid X:q^a d u+1\in\mathbb P\}.
$$

只对 $X$ 偶数积分，记 $D(X)$ 为正偶约数个数。
定义 $C(X)=(\min(T_2,4),\min(T_3,2),1_{T_5>0},1_{T_7>0},1_{T_{11}>0})$。
所算结果是 96 个非负数 $K_C$ 和公共误差 $\epsilon$，存在 $e_C\ge0$、$\sum_C e_C\le\epsilon$，使

$$
\sum_{q\ge5003} E[1_{C(X)=C}\gamma_q(Z_q-\delta_q)_+]\le K_C+e_C.
$$

各处 $q$ 只在素数中求和。

先处理有限区间。把 $q$ 按连续素数组 $[l,r]$ 分开，组内 $\delta_q=\delta$ 不变。
在整组用 $T=\prod_{13\le p\le r}p^{T_p}$ 替代 $T_{<q}$。因为只会增加约数，费用不减。令 $h=\delta(q-1)$，$f_t(y)=(y-t)_+$，
$Y_n(X)$ 为 $2\mid u\mid X$ 中满足给定筛选的个数。筛选保留 $nu+1$ 为素数的全部候选。把 $\delta$ 分配为 $\sum_{a\ge1}q^{-a}h$，再对 $\tau(T)$ 个约数使用凸性，得

$$
\gamma_q(Z_q-\delta)_+\le
 \sum_{a\ge1}\frac{\gamma_q}{q^a}\sum_{d\mid T}
 f_{h/\tau(T)}(Y_{q^a d}(X)).
$$

对每个 $T_p=e$，置 $k=\lfloor\log_2(e+1)\rfloor$，独立地令

$$
J_p=\begin{cases}
 k&\text{概率 }2^{k+1}/(e+1)-1,\\
 k+1&\text{其余概率}.
 \end{cases}
$$

于是 $E[2^{-J_p}\mid T_p=e]=1/(e+1)$。
故 $J=\sum_{13\le p\le r}J_p$ 满足 $E[2^{-J}\mid T]=1/\tau(T)$，由 $t\mapsto f_t(y)$ 的凸性可再把 $f_{h/\tau(T)}$ 上界为 $E[f_{h2^{-J}}\mid T]$。这一步必须对分母的倒数匹配均值。直接把约数数目的均值舍入到二的幂不保证方向。

在格点

$$
\mathcal G=\{0,1,2,3\}\ \cup\ \{i2^j:4\le i\le7,\ 0\le j\le13\}\ \cup\ \{65536\}
$$

上将 $f_t$ 线性插值，超过末点时固定为末点值，仍是上界。将 $q$ 按 $\lfloor\log_2 h\rfloor$ 和
$\lfloor8h/2^{\lfloor\log_2h\rfloor}\rfloor$ 及当前参数分组。给定 $J$ 后，在每组首末点检验 $h2^{-J}$ 处于同一对相邻格点之间，或全组均超过末点。两格之间的权重随 $q$ 线性变化。具体地，记 $\theta_q=(q-l)/(r-l)$（单点组取零），左端插值系数在 $q=l,r$ 分别为 $b_0/D_0,b_1/D_0$，则对整组使用

$$
(1-\theta_q)b_0/D_0+\theta_q b_1/D_0.
$$

## 2. 全部质量的上界

在 $a=1$ 先用 $W=1155=3\cdot5\cdot7\cdot11$。对 $X\le10^{10}$，取

$$
Y_i(X)=\#\{2\mid u\mid X:(iu+1,W)=1\},\qquad i=qd\bmod W .
$$

因 $q\ge5003$，所有候选均大于轮内素数，且 $qd$ 对 $W$ 互素。对 $X>10^{10}$ 或 $a\ge2$ 只取 $D(X)$。高次幂总系数是 $\gamma_q/[q(q-1)]$。

权重 $P(X=x)=16/(77x)$ 对每个 11-光滑正整数成立，$ED=77/32$。记 $A_{i,t}$ 为 $E_X f_t(Y_i)$ 的上界，用

$$
A_{i,t}=\frac{77}{32}
 -\sum_{\substack{2\mid x,\ x\le10^{17}\\x\ {\rm 11\text{-}smooth}}}
 \frac{\lfloor10^{17}\cdot 16/(77x)\rfloor}{10^{17}}
 [D(x)-f_t(Y_i(x))].
$$

令 $M_t=\max_i A_{i,t}$。高次幂同式用 $Y_0=D$。这两个估计的误差始终非负。

计算 $J\le23$ 和每个 $e\le13$ 的约数权重。对每个 $p$ 乘上

$$
1-\gamma_p/p+\sum_{e=1}^{13}
 \gamma_p(p-1)p^{-e-1}(e+1)\,E[z^{J_p}\mid T_p=e].
$$

对系数逐次相乘，保留到次数 23。正项的上、下端点分别按 $10^{-45}$ 向上、向下取整。整个 $E\tau(T)=\prod_{13\le p\le r}(1+\gamma_p/(p-1))$ 用向上端点。减去所有保留系数的下端点，所得遗漏质量全部按格点零收费。
对每组用 $\sum(\gamma_q/q)(1-\theta_q)$、$\sum(\gamma_q/q)\theta_q$ 乘上两端的插值系数，得到每个格点的一次幂权重上界 $F_t$。高次幂用同法得 $F_t'$。因此初始总界为

$$
B=\sum_t [F_t M_t+F_t' A_{0,t}].
$$

程序将 $B$ 向上取整至 $10^{-16}$。预处理、分组与全部质量计算在 near_prepare.py。

## 3. 两套独立下界的使用

令 $H_{i,t}$ 表示保留次数、指数内一次幂的实际约数质量，包含 $\gamma_q/q$，按 $qd\bmod W=i$ 和插值阈值 $t$ 分类。第一套下界 $\widetilde H\le H$ 由 near_spatial.cpp 直接得出。对同一个次数更新，每个 $e$ 不乘 $e+1$，改为把各项分别移至 $v p^j\bmod W$，$0\le j\le e$，原角位置为 $v$。每组结束后把角位置移至 $qv\bmod W$，带上插值权重。所有正量在格距 $2^{-58}$ 向下取整，使用无符号 128 位中间乘积，检查累加不溢出。对 $q$ 的两个系数先在 $10^{-24}$ 向下取整，随后转至二进格距，方向不变。

另一套下界仅用来估算进一步筛选所省的真实费用。用 $G_C$ 表示第 4、5 节得到的节省量下界。因为在一次幂的整个质量上都可增加试除条件，$G_C$ 只需下界整个质量上的改进，两套下界不需要相互包含。分配给每个小秩格的数为

$$
K_C=\left[\sum_{x\le10^{17},\,C(x)=C}
 P(X=x)\sum_{i,t}\widetilde H_{i,t} f_t(Y_i(x))-G_C\right]_+ ,
$$

其中第一项按上端点计算。所有未分配的余项用下式控制

$$
B-\sum_{i,t}\widetilde H_{i,t} M_t+
 \left(\frac{77}{32}-\sum_{x\le10^{17}}\underline{P(X=x)}D(x)\right)
 \sum_{i,t}\widetilde H_{i,t}.
$$

理由是 $F_t\ge\sum_i H_{i,t}$，而未保留的 $H-\widetilde H$ 总质量始终可按 $M_t$ 计。高次幂与截断误差均包含于 $B$。程序对 $\widetilde H$ 仅在 $K_C$ 的正项将各质量向上取整到 $10^{-13}$。末格点 65536 在直接分配时舍去，避免对不计费的前置区间产生扣除。

## 4. 进一步筛除与矩估计

以下是 [Pérez Note 14](https://github.com/sergiopereez/erdos-273/tree/main/notes/14) 的二阶矩思想在本权重上的应用。对固定 $X=x\le10^{10}$ 和 $n=qd$，令 $y$ 为通过 $W$ 的个数，$m$ 为通过 $g=105$ 的个数。用试除素数 $13\le p\le P$ 继续剔除候选。记 $C_p,C_p'$ 分别为通过 $W,g$ 且 $p\mid nu+1$ 的个数，$C'_{ps}$ 为通过 $g$ 且同时被 $p,s$ 击中的个数。置

$$
S=\sum C_p,\quad S'=\sum C'_p,\quad B'=\sum_{p<s} C'_{ps}.
$$

若 $R$ 为在 $W$ 之后实际剔除的不同候选数，则对 $0\le c\le1$

$$
R\ge cS-a(c)B',\qquad a(c)=\max_{j\ge2}\frac{2(cj-1)}{j(j-1)}
$$

（$c=0$ 另取 $a=0$）。这是逐个候选按命中次数 $j$ 检查的结果。用 $g$ 的成对命中数只会增加扣除。

令 $L=(y-t)_+$。从粗上界中可扣的真实节省量为 $\min(R,L)$。当 $m\le t$ 它为零。其余状态按 $\lfloor8t/m\rfloor$ 分成八组。每个 $x$ 和每组的积分均不归一化。若 $A=S$ 在 $L>0$ 时成立，另在 $L=0$ 时置 $A=S'$，则

$$
\min(R,L)\ge c A-a(c)B'-(cS'-L)_+.
$$

当 $L=0$ 右端为非正，其他情况用 $S\le S'$。最后的罚项由 Cauchy–Schwarz 给出

$$
2E(cS'-L)_+
 \le cE S'-E L+
 \sqrt{E1\,[c^2 E(S'^2)-2cE(S'L)+E(L^2)]}.
$$

还有不需平方矩的下界。因为 $R\le y$，有

$$
\min(R,L)\ge c\frac{L}{y}S-a(c)\frac{(m-t)_+}{m}B'
$$

并约定零分母时相应分式为零。
对各组取这两项下界、零和 $c=k/64$（$1\le k\le64$）中最大的。计算 $a(c)$ 枚举 $2\le j\le130$ 足够，因 $j\ge2/c$ 后相邻值不增。最后用 $16/(77x)$ 逐个 $x$ 乘回，向下取整。超过二阶矩计算范围时只用线性下界，再往外不作扣减。

## 5. 正子测度和乘法群变换

为了在每个模数上使用同一正测度，限制每个 $p\ge5003$ 的分段内至多出现一个非零秩，且该秩等于一。此限制也施加到增广后的当前段。令

$$
P_0(r)=\prod_{13\le p\le r}(1-\gamma_p/p),\qquad
 c_p=\gamma_p(p-1)/(p-\gamma_p).
$$

相对于全零状态，秩 $e\ge1$ 的权重比是 $c_p p^{-e}$。因为 $c_p\ge\gamma_p$，段内唯一非零项可降为 $\gamma_p/p$。记

$$
\alpha_p=\left\lfloor10^{24}(1-\theta_p)\gamma_p/p\right\rfloor10^{-24},
\quad
 \beta_p=\left\lfloor10^{24}\theta_p\gamma_p/p\right\rfloor10^{-24}.
$$

段内非零秩的权重比再降为 $\alpha_p+\beta_p$。作为计费的 $q$ 时，两个插值权重也采用 $\alpha_q,\beta_q$。这两个用途可同时实行，即使当前段占用的素数恰好为 $q$，仍分别是上面增广模型中秩因子和计费因子的下界。
$P_0(r)$ 用逐项向下取整的 $10^{-45}$ 格，再降为 $10^{-24}$ 的格点。

用模数 $W$ 计算 $E1,EL,E(L^2)$，用 $Wp$ 计算 $EA,ES',E(S'L),E[(L/y)S]$ 及平方矩中的对角项，模数 $gps$ 计算成对命中与平方矩中的交叉项。所有这些矩都只需知道 $n=qd$ 在相应模数上的单位剩余类。若 $p\mid n$，则不可能命中 $p$，故包括 $p$ 的单项或成对项均为零。

对上述任一乘法群取特征 $\chi$，在非单位处延为零，且约定 $\chi(p)^0=1$。前缀 $13\le p<5003$ 的局部因子为

$$
A_p(z,w)=1+\sum_{e=1}^{13}\frac{c_p}{p^e}(1+w+\cdots+w^e)
 E[z^{J_p}\mid T_p=e].
$$

写 $A_p=1+\sum C_{p,k}(w)z^k$，$\log A_p=\sum L_{p,k}(w)z^k$。
从形式导数得到

$$
L_{p,k}=C_{p,k}-\frac1k\sum_{h=1}^{k-1}h L_{p,h} C_{p,k-h}.
$$

$L_{p,k}$ 中 $w^j$ 的系数记到群环的 $p^j$ 位置，略去非单位位置。向前变换即得到
$L_k(\chi)=\sum_p L_{p,k}(\chi(p))$。前缀的乘积系数 $V_k$ 可由

$$
V_0=1,\qquad V_k=k^{-1}\sum_{h=1}^k h L_h(\chi)V_{k-h}
$$

恢复。

在每段令 $A=\sum_p\alpha_p\chi(p),\ B_1=\sum_p\beta_p\chi(p),\ C_1=\sum_p(\alpha_p+\beta_p)$。
先从高次数到低次数做
$V_k\gets V_k+(A+B_1+C_1)V_{k-1}$。
再按本段第 $k$ 个插值系数将

$$
P_0(r)V_k(A b_0+B_1 b_1)/D_0
$$

累积至左格点，右格点用 $D_0-b_i$ 代替 $b_i$。最后对每格点作逆变换。若只计算更远的分段，前置段保留对 $V_k$ 的更新，计费一律转到最后一个虚格点。该格点大于所有计算的低秩约数数目，既不计费也不参与节省量。

计算 $C'_p C'_s$ 时，取 $u,v$ 两个有序的偶约数，要求通过 $g$ 并且
$n=-u^{-1}\bmod p,\ n=-v^{-1}\bmod s$。
把对应角质量赋给 ${\rm lcm}(u,v)$，再作各素因子方向的约数和变换，便同时得到所有 $X$ 的贡献。对角项 $p=s$ 要求两逆元相同。成对重复命中用同一个 $u$。这样无须逐个枚举巨大的乘积 $T$。

## 6. 数值误差界

公共程序只用有符号或无符号整数、最近舍入 binary64 及整数判定的平方根。编译时关闭 fast-math 和乘加收缩。最终使用 near_price.py 的整数输出，运行进度中的 raw cost 只作观察。

**对数系数。** 预处理中 $C_{p,k}$ 的所有正系数按 $10^{-45}$ 向下取整。一次求和的全部误差在系数绝对值和范数下不超过
$2\sum_{e=1}^{13}(e+1)10^{-45}=208\cdot10^{-45}$。
对任意 $p\ge13$，

$$
\|A_p-1\|_1\le\frac{2(2p-1)}{(p-1)(p-2)}<0.38.
$$

于是 $\|\log A_p\|_1<1$。第 $k$ 次对数递推的 $w$ 次数至多 $13k$。乘法后只在更新一整项时取整，故设所有次数合起来的递推误差为 $D$，则

$$
D\le 416\cdot10^{-45}+0.38D+
       10^{-45}\sum_{k=1}^{23}(13k+1)<0.38D+6000\cdot10^{-45}.
$$

从而 $D<10^4\cdot10^{-45}$。再把传给 C++ 的每个系数向下取到 $10^{-24}$，第 $k$ 项每个素数增加的误差不超过 $(13k+1)10^{-24}$。对正负系数都计绝对误差。

**单位根。** near_roots.py 用 Machin 公式
$\pi=16\arctan(1/5)-4\arctan(1/239)$ 和各 50 项交错级数。
弧度先向下取整至 $10^{-40}$，在 $0\le x<7$ 上按 Taylor 递推各求 65 项，截断小于 $7^{130}/130!<10^{-40}$。
每次递推误差最多 $10^{-40}$，从某个步骤到以后全部项的放大和不超过 $\sum 7^j/j!<1100$。取整到 $10^{-18}$ 后分量误差小于 $2\cdot 10^{-18}$。令 $u=2^{-52}$，整数转 binary64 及除法后每个复单位根的欧氏误差小于 $4u$。

**变换误差。** 对基数 $r$ 的一次蝶形，每个输出的绝对误差至多
$(40+6r)u\sum|x_i|$。确实，乘上一个近似单位根的根误差和两实乘相加的算术误差总共不超过 $12u|x_i|$，必要时再乘一次旋转因子。直接求和的每个分量最多累计 $r$ 次舍入，合计小于 $4ru\sum|x_i|$，余量覆盖高阶项。特殊基数二的公式也满足此界。前向各级形成每行时合并的输入支集不重叠。逆向各级除以 $\sqrt r$ 后是酉矩阵，误差算子在二范数下至多 $\lceil\sqrt r\rceil(40+6r)u$。因此整次向前变换的逐点误差可用 $fu$ 乘原向量一范数，整次逆变换的二范数误差可用 $gu$ 乘输入逐点模的最大值。这里

$$
f=20+\sum_r(40+6r),\qquad
 g=20+\sum_r\lceil\sqrt r\rceil(40+6r).
$$

沿各循环群的每个基数分别计一次，包括重复的基数。常数 20 覆盖输入二进转换、最终除法及各级界相乘的交叉项，在运行中所有 $g<6000$。不正常小数产生的绝对误差也可单独计 $10^{-300}$ 每次，远小于下述整数上端点每次额外增加的 $10^{-45}$。

**传递。** near_price.py 的 fft_errors 直接用整数传播上述界。每个复向量用一对非负数 $v,w$ 表示，前者同时上界精确值与计算值的逐点模，后者上界逐点误差。若两项的模和误差分别是 $v_1,w_1$ 和 $v_2,w_2$，乘积的误差可按 $v_1w_2+v_2w_1$ 传播，另加算术舍入。前缀递推采用 $400u$ 乘绝对值和的舍入界，因最多 23 项，每项一次复乘、一次常数乘、一次累加，最后除以 $k$。每段更新 $V_k$ 另以 $40u$ 乘各项模的和计入。插值系数与按两端加权的变换量合计以 $(f+80)u$ 乘该段总质量计入，覆盖右端的 $1-b_i/D_0$ 近零消减。质量累计时另加 $4u$ 乘绝对值和。每项舍入余量按 $10^{-45}$ 向上取整后另加一格。最后加上 $gu$ 乘该格点的模上界，得到每格点角质量的二范数误差 $\eta_t$。取实部并把负分量截为零不会增加误差，因为精确角质量非负。

**对矩的影响。** 对每个 $x$ 只计 $t<D(x)$ 的 $\eta_t$。在固定单项或交叉项和固定 $u,v$ 下，角向只有每个基础轮剩余类至多一个位置非零，故可用 Cauchy–Schwarz 将误差乘以 $\lceil\sqrt{\varphi(W)}\rceil$ 或 $\lceil\sqrt{\varphi(g)}\rceil$。记对格点和模数累加后的基准、单项及成对项误差为 $e,f_1,g_1$。按顺序

$$
E1,\ EL,\ E(L^2),\ EA,\ ES',\ EB',\ E(S'^2),\ E(S'L),
 \ E(LS/y),\ E((m-t)B'/m)
$$

各组的绝对余量可分别取

$$
e,\ De,\ D^2e,\ Df_1,\ Df_1,\ Dg_1,\ D^2(f_1+2g_1),
 \ D^2 f_1,\ Df_1,\ Dg_1 .
$$

剩余正项累加在每条路径上少于 $10^6$ 次运算，例如在固定最小公倍数处低秩约数的有序对至多 $360^2$，每组的低角与阈值组合少于 $480\cdot61$，外层合并至多 436 次。因此对计算值附加双向相对余量 $10^{-9}$ 足够。最终十项按方向上、下、上、下、上、上、上、下、下、上取至 $10^{-25}$ 格。平方根上端点只用整数平方比较。每个 $x$ 的加权节省向下取整，格表输出向上取整至 $10^{-16}$。

## 7. 复算说明

使用支持 128 位整数的 GCC、Python 3 和 NumPy。下列命令在本目录执行。near.params 是 Note 8 的分段有理数表，tuned.params 仅自 5003 起改变 $\delta$。tuned.json 与 tuned.params 两种格式的内容相同。预处理可直接从原分段列表生成参数文本。为避免混用，下面显式重建。

~~~sh
python3 - <<'PY'
from pathlib import Path
import json
from tail273 import schedule
for n,s in [('near',schedule()),('tuned',json.loads(Path('tuned.json').read_text()))]:
    Path(n+'.params').write_text(''.join(' '.join(map(str,a))+'\n' for a in s))
PY
python3 near_roots.py
g++ -O3 -march=native -std=c++17 -ffp-contract=off -fno-fast-math -fopenmp near_bound.cpp -o near_bound
g++ -O3 -march=native -std=c++17 near_spatial.cpp -o near_spatial
g++ -O3 -std=c++17 prime_prefix.cpp -o prime_prefix
./prime_prefix 39 > prime39.txt
~~~

Note 8 原参数的整段估计，筛至 139。

~~~sh
python3 near_prepare.py
./near_bound near near_run 1000000 100000000 139 3
./near_spatial near.dat near.params near.full
python3 tail273.py --counts prime39.txt --cutoff 400000 --ratio 32
python3 near_price.py near.dat near_run.bin --cells n8cells.txt --wheel near.full --far 1285009050633
~~~

这里末两行的整数衔接以 $10^{-16}$ 为单位。远端部分见 E273-tail.md。得到

$$
\sum_C K_C+\epsilon \le 0.0048232189605933,\qquad
 \epsilon=0.0001321979423567 .
$$

near_price.py 先报告只按 Fourier 子测度回收角度差额的中间值。应采用最后一行直接按第一套秩下界分格后的结果。

保持 $p<5003$ 完全不变，另把 $\delta_p$ 在 5003、10007、20011、50021 和 100003 起的五段分别设为
$0.410,0.430,0.460,0.480,0.500$。两个有限区间分别估算。第二个区间在累积秩时仍从头开始，只对 $q\ge400001$ 收费。超过 400 万的费用只在第二张表中附加一次。

~~~sh
python3 near_prepare.py --schedule tuned.json --output tuned
./near_bound tuned tuned_run 10000000 1000000000 127 2
./near_spatial tuned.dat tuned.params tuned.full
python3 near_price.py tuned.dat tuned_run.bin --cells tunednear.txt --wheel tuned.full
python3 near_prepare.py --schedule tuned.json --start 400001 --limit 4000000 --output tunedfar
./near_bound tunedfar tunedfar_run 1000000 100000000 47 1
./near_spatial tunedfar.dat tuned.params tunedfar.full
python3 tail273.py --counts prime39.txt --cutoff 4000000 --ratio 32 --schedule tuned.json
python3 near_price.py tunedfar.dat tunedfar_run.bin --cells tunedfarcells.txt --wheel tunedfar.full --far 207784439198
python3 near_combine.py tunedcells.txt tunednear.txt tunedfarcells.txt
~~~

每张表首行第一项为尺度 $10^{16}$，最后一项为该尺度下的公共余项。接下来的 96 行前五项给出 $C$，后两项之差除以尺度即 $K_C$。多线程运行可能改变浮点加法顺序，误差界已经包含每一种加法次序。

改动 5003 以后参数所得的整数结果如下。

| 素数范围 | 含公共余项的上界 | 公共余项 |
|---|---:|---:|
| $5003\le q\le 400000$ | 0.0041752760031342 | 0.0000032301732831 |
| $q>400000$ | 0.0001372919666957 | 0.0000207942146373 |
| 合计 | **0.0043125679698299** | **0.0000240243879204** |

故 tunedcells.txt 的 96 个格值之和为 $0.0042885435819095$。该表只替换 $q\ge5003$ 的费用，不能从别人的合并费用表中无依据地减去一项猜测的旧成本。若 $p<5003$ 的秩参数改变，须用新参数重新计算本节各表。

## 8. 本次使用的 $\delta=0.32$ 前缀与高段表

用于中段分拆时，取 high32.json 和 high32.params 中的同一组数据。每行是起点 $p_0$、分子 $n$、分母 $d$，从该行起至下一行之前均为 $\gamma_p=n/d$。在 $p<103$ 与上节一致，从 103、5003、10007、20011、50021、100003 起分别取

$$
\delta_p=0.320,\quad0.410,\quad0.430,\quad0.460,\quad0.480,\quad0.500.
$$

此处重新计算从 13 起的完整秩分布。中段对 $qd$ 使用的截断点和试除规则均不影响本节。

在 GNU/Linux 的 x86-64 小端环境运行下列命令。需要支持 128 位整数和 OpenMP 的 GCC，Python 3.10 以上及 NumPy。C++ 中使用最近舍入、保留次正规数的 IEEE 754 binary64。各程序以当前目录为工作目录。输入是 high32.json 中的有理数表，其他数据文件均由下列命令生成。

~~~sh
python3 - <<'PY'
from pathlib import Path
import json
a=json.loads(Path('high32.json').read_text())
Path('high32.params').write_text(''.join(' '.join(map(str,row))+'\n' for row in a))
PY
python3 near_roots.py
g++ -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math -fopenmp near_bound.cpp -o near_bound
g++ -O3 -std=c++17 -march=native near_spatial.cpp -o near_spatial
g++ -O3 -std=c++17 prime_prefix.cpp -o prime_prefix
./prime_prefix 39 > prime39.txt
python3 high32.py --threads 2
~~~

high32.py 的两个 C++ 估计程序都包含 near_fft.hpp。标准高段编译不设置 LATE_PULSE 或 LATE_MIDDLE，无需中段的 C++ 文件。Python 文件除 high32.py、near_roots.py 外还需 near_prepare.py、near_price.py、near_cells.py、near_combine.py 和 tail273.py。最后一条命令展开为以下计算，两个有限区间的试除上界分别取 127 和 47。

~~~sh
python3 near_prepare.py --schedule high32.json --output high32
./near_spatial high32.dat high32.params high32.full
./near_bound high32 high32_run 10000000 1000000000 127 2
python3 near_price.py high32.dat high32_run.bin --cells high32near.txt --wheel high32.full
python3 near_prepare.py --schedule high32.json --output high32far --start 400001 --limit 4000000
./near_spatial high32far.dat high32.params high32far.full
python3 tail273.py --counts prime39.txt --cutoff 4000000 --ratio 32 --schedule high32.json
./near_bound high32far high32far_run 1000000 100000000 47 2
python3 near_price.py high32far.dat high32far_run.bin --cells high32farcell.txt --wheel high32far.full --far 327095932658
python3 near_combine.py high32cells.txt high32near.txt high32farcell.txt
~~~

tail273.py 的有限素数计数和无穷尾部均使用 E273-tail.md 的整数上界，产生的整数 327095932658 只加一次。代码中唯一用浮点数决定素数计数范围的地方是 prime_prefix.cpp 的平方根，紧随其后的两个整数平方不等式保证结果正确。有限区间前缀的两张表分别有 55 组和 83 组，使用同一个 61 点阈值网格。后一张表在 $q\le400000$ 不收费，仍完整更新秩分布。

下表的整数均以 $10^{-16}$ 为单位。两次取整可能使重算结果的末几位随并行次序略有变化。

| 区间 | 96 格之和 | 公共余项 | 含公共余项 |
|---|---:|---:|---:|
| $5003\le q\le400000$ | 58774769109038 | 44357673869 | 58819126782907 |
| $q>400000$ | 1738476491504 | 327324483222 | 2065800974726 |
| 合计 | 60513245600542 | 371682157091 | 60884927757633 |

故本组参数下 $\mathcal C(5002)\le0.0060884927757633$。使用 high32cells.txt 分格时，加上公共余项 $0.0000371682157091$ 即可。

### 对第 6 节误差计算的补充

令 $\rho=2^{-52}$。每个实际调用的二进蝶形或奇素数基数蝶形都在一条循环群轴上运算。轴长度为 $n$ 且首基数为 $r$ 时，写原下标为 $j+nb/r$。先对 $b$ 作长度 $r$ 的变换，记其输出下标为 $h$，再乘 $\exp(2\pi i jh/n)$。在长度 $n/r$ 上继续分解 $j$，正得到频率下标 $h+r\ell$。输出的下标顺序在每个卷积因子中完全一致。逆变换反序并共轭，最后除以全群大小。因此第 5 节所用乘积是普通群卷积，没有额外的归一化因子。

记 ${\cal R}$ 为一次变换的全部基数，含重数。前向每一级的误差乘子是 $1+(40+6r)\rho$，逆向是 $1+\lceil\sqrt r\rceil(40+6r)\rho$。逆向来自每个分块的坐标误差界乘 $\sqrt r$ 并按该级的 $\sqrt r$ 归一化。分块互不交叠，合并时二范数不再引入个数因子。各乘子的线性增量之和不超过 $6000\rho$。由

$$
e^v-1-v\le v^2\quad(0\le v\le1/2),\qquad (6000\rho)^2<10^{-7}\rho
$$

可知第 6 节的常数 20 足以容纳交叉项、整数到浮点数转换、除法和逆变换的最终缩放。逆变换归一化后的二范数从输入逐点最大值开始，因为变换前的二范数至多为该最大值乘群大小的平方根。

near_price.py 在标准尺度 $10^{45}$ 上用整数上端点传播。记 $X_h,Y_h$ 分别为前缀对数第 $h$ 项的模和误差上界，$v_k,w_k$ 为乘积系数对应的界。除向上取整和额外一格外，递推的模与误差起始量为

$$
a_k=\frac1k\sum_{h=1}^k h X_h v_{k-h},\qquad
 b_k=\frac1k\sum_{h=1}^k h (Y_h v_{k-h}+X_h w_{k-h}).
$$

两项均加 $400\rho a_k$，分别得 $v_k,w_k$。在一段内记 $c=\sum(\alpha_p+\beta_p)$，$f$ 如第 6 节，取 $e=(f+40)2c\rho$。由 $|A+B_1+C_1|\le2c$，更新前的 $v_k,w_k$ 分别加上 $(2c+e)v_{k-1}$ 和 $(2c+e)w_{k-1}+e v_{k-1}$，再把新模上界的 $40\rho$ 倍同时加到二者。程序从最高次数向下操作。

当某个插值格点的精确计费系数模上界为 $h$ 时，用 $e_h=(f+80)\rho P_0(r)c$ 作该系数的误差上界。这里 $P_0(r)$ 表示已经下取整的零秩权重。因两个插值系数均在 $[0,1]$，输入整数转 binary64 后再除法所致的绝对误差不超过 $4\rho$，用 1 减去插值系数的绝对误差不超过 $6\rho$。与零秩权重相乘、复数的加权及最后一次复乘均包括在 80 之内。于是累计角质量的模增加 $(h+e_h)v_k$，误差增加 $(h+e_h)w_k+e_hv_k$，二者还加当前总模的 $4\rho$ 倍。经过逆变换后的绝对余量按第 6 节式子计。

下表列出各组的最大前向、逆向常数 $(f,g)$，以及把格点全部相加并计入模数个数和基础轮单位类数平方根之后的误差上界。末列单位为 $10^{-12}$。

| 试除至 | 模数 | 个数 | $(f,g)$ | 绝对余量合计上界 |
|---:|---|---:|---:|---:|
| 127 | $W$ | 1 | $(408,866)$ | 203 |
| 127 | $Wp$ | 26 | $(818,3834)$ | 9954 |
| 127 | $105ps$ | 325 | $(1034,5626)$ | 50159 |
| 47 | $W$ | 1 | $(408,866)$ | 487 |
| 47 | $Wp$ | 10 | $(638,1860)$ | 6272 |
| 47 | $105ps$ | 45 | $(742,2074)$ | 9706 |

所有随后的矩都由非负乘加及正除法给出，直到 near_price.py 按方向转成有理数。一个有序约数对在其最小公倍数处加入，再经整除格上的和变换传播。在固定最小公倍数上最多相加 $360^2$ 项。即使把格点、基础轮和试除素数组的累计次数都相加，单一路径仍短于 $10^6$ 次浮点运算。故每条路径相对误差小于 $(1-\rho)^{-10^6}-1<3\cdot10^{-10}$，从计算数向两边各放宽 $10^{-9}$ 足够。上述正项运算中的极小绝对下溢误差亦可按每次 $10^{-300}$ 计，包含在每格逆变换余量最后额外的 $10^{-45}$ 中。所有整数表的最终加减、开方上端点和取整均不再用浮点数。
