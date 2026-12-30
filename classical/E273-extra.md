# Erdős 273 远端的附加试除

本节和 E273-middle.md 使用相同的原题参数、$W=1155$、$g=105$、二进整数网格、分割点 $10^{11}$ 及边界费用。现只对

$$
103\le q<5003,\quad n=qd>10^{13},\quad d\mid T_{<q}
$$

再增加试除。此前在 $10^{11}<n\le10^{13}$ 上从通过 97 到更强筛选的直接节省可以原样保留。

## 1. 只向一部分约数增设试除

记 $\mu$ 为 E273-middle.md 在一次幂试除阶段使用的公共有理数子测度。它已限制到 $qd>10^{11}$。其原子只需记 $q,d,J$ 及阈值插值后所在的整数格点 $t$。令 $\nu\le\mu$，且 $\nu$ 支持于 $qd>10^{13}$。将每个原子分为 $\nu$ 与 $\mu-\nu$ 两份。第一份试除到 127，第二份仍试除到 97。试除规则不同不影响逐点的命中数不等式及积分后的二次矩不等式。

在原来的矩表上，只需增加新试除素数 $p>97$ 的一阶项、自乘项和所有 $\max(p,s)>97$ 的相异素数对交叉项，这些增量按 $\nu$ 积分。原有 $E1,EL,EL^2$ 及全部只涉及 $p,s\le97$ 的项不动。试除集合扩大只能增加真实节省，因此按原来的 97 表或新的混合表给出的节省下界可逐组取最大。对于 $qd>10^{13}$ 上如需再增加直接试除，可以从通过 127 算起。

## 2. 只使用安全支撑的子测度

以下所有除 $R=2^{32}$ 的系数沿用 E273-middle.md。将素数分成

$$
I_j=\{p:2^j\le p^2<2^{j+1}\}.
$$

计费素数选取 $q\in I_j,\ 17\le j\le24$，仍须 $q\le5002$。对每个 $q$ 只允许 $d$ 使用更早的区间，并强制 $I_j$ 中 $q$ 以前的秩为零。其零秩概率已包括在共同的 $P_0(q)$ 中。记 $r_i=\sum_{p\in I_i}v_p(d)$，只保留

$$
0\le r_i\le\min(2,|I_i|),\qquad \sum_{i<j}r_i\le10.
$$

令 $l_j=\min I_j$，取最小整数 $b_j$ 使 $2^{b_j}l_j^2>10^{26}$。再要求 $\sum_{i<j}i r_i\ge b_j$，这保证 $(qd)^2>10^{26}$。所有限制都只会删去非负原子。

对于 $p^e\Vert d$，只保留对应 $J_p=e$ 的项。于是 $e=1,2$ 的因子为
$c_p=[z]A^*_{p,1}(z)$ 和 $d_p=[z^2]A^*_{p,2}(z)$。
将 $c_p,d_p$ 的分母统一为 $R$。模试除轮的乘法特征 $\chi$ 在非单位上为零。则区间 $I_i$ 内，选取总次数为 0、1、2 的角因子分别为

$$
1,\qquad E_i=\sum_{p\in I_i} c_p\chi(p),\qquad
 F_i=\frac12\left(E_i^2-\sum_{p\in I_i}(c_p^2-2d_p)\chi(p^2)\right).
$$

将平方展开即可见 $F_i$ 包含两个相异素数各一次和一个素数两次，且均不重复。

还须计入没有在 $d$ 中选取的素数的秩。对区间 $I_i$ 的 $A^*_{p,0}$，程序按 $p$ 递增逐项检查系数不增。选取次数为 $r$ 时，至多删除 $r$ 个因子，故可用删去该区间最小的 $r$ 个素数后余下的乘积 $U_{i,r}$ 作每一系数的共同下界。对 $r=2$ 且只用一个素数的情形，该下界仍有效。所有正系数乘法逐次按 $2^{-48}$ 格向下取整。

采用以下递推合并区间。用 $P(i,k,b)$ 表示只考虑前 $i$ 及更早各段，总计选 $k$ 次、$\sum_{\ell\le i}\ell r_\ell\ge b$ 的角因子之和。记 $H(i,k,b)$ 为对应所有选择的未选素数秩多项式的逐系数共同下界。初始 $P(6,0,b)=1,\ H(6,0,b)=1$ 当 $b\le0$。不可能的情形不参加最小值。递推式为

$$
P(i,k,b)=\sum_{r=0}^2 P(i-1,k-r,b-ir)\,(1,E_i,F_i)_r,
$$

$$
H(i,k,b)=\min_{r}\bigl[H(i-1,k-r,b-ir)U_{i,r}\bigr],
$$

后式在每个次数上独立取最小。两式均限制 $r\le|I_i|$。对同一个 $i,k$，门槛 $b$ 可替换成不小于它的最小可达到整数，从而压缩递推表。计费区间 $j$ 对总次数 $a\le15$ 的角权重是

$$
V_{j,a}(\chi)=
 \sum_{1\le k\le\min(10,a)}
 P(j-1,k,b_j)\ [z^{a-k}]H(j-1,k,b_j).
$$

取共同下界发生在对每种约数选项的非负实数系数上，与特征的复数值无关。

## 3. 与原来阈值对齐

对 $q$ 属于同一段的素数，按照每个可能总次数 $a$ 在原网格中的左格点组成的向量分组。在阈值 $\delta_q(q-1)/2^a<16$ 时，原分组的左右两格插值系数 $A_q,B_q$ 关于 $q$ 都是仿射函数。在阈值不小于 16 时，原程序直接上取到一个整数格点，在这一组内取 $A_q=1,B_q=0$。记原来以 $R^{-1}$ 为单位的两份整数计费权重为 $x_q,y_q$，未插值的整数权重为 $w_q$。对每个 $q$ 取最大整数 $w_q^*\le w_q$，使所有涉及的 $a$ 同时满足

$$
w_q^* A_q\le x_q,\qquad w_q^* B_q\le y_q .
$$

设组内最小和最大素数为 $l,r$，$\theta=(q-l)/(r-l)$，单个素数时取零。用两列
$\lfloor(1-\theta)w_q^*\rfloor,\lfloor\theta w_q^*\rfloor$
乘上两端的实际插值系数。这两个端点系数还分别向下舍入到 $2^{-48}$ 格。因插值关系仿射，所保留的每个整数格点的权重都不超过对应原权重。程序同时用有理数检查此事。对同一个 $q,d,a,t$ 原子，上节的共同系数下界和这里的权重下界可以相乘，故得到真正的 $\nu\le\mu$。

将每列整数除以 $R$，按 $q$ 的单位角位置归并，求正向变换。用变换结果乘 $V_{j,a}(\chi)$ 和两端相应的插值系数，按目标格点加总后作逆变换。这便给出第 1 节所需的所有新增模数的角质量。这里使用同一个原子分拆，即使 $p,s$ 中有素数恰好整除 $d$，相应试除命中数为零，该项从单位群中舍去仍成立。

## 4. 误差和复算

extra_data.py 的权重、支撑与递推表均以整数计算。子测度的频谱通过 extra_hist.hpp 和 near_fft.hpp 计算。单位根、变换的误差及最终矩的方向舍入，均使用 E273-near.md 第 6、8 节的界。这里中间运算的误差由 extra_errors.py 单独传递。对复量用 $(a,e)$ 表示精确值与计算值的模上界以及二者的绝对误差上界。加法按分量相加；乘法先取 $(ab,af+be)$，其中第二个乘数的界为 $(b,f)$。全部上界都在 $10^{-45}$ 格向上取整。对原始频谱先用对应整数系数的绝对值和作模上界，再计入正向变换误差。

记 $\rho=2^{-52}$。一个递推节点由至多两个复数乘积与一个复数相加得到，或对应 $F_i$ 中的平方、减法与二分。这里把未消减前的模之和乘 $64\rho$ 加入模与误差上界。此数足以覆盖每个乘积两项实乘与加减、以及后面的两次复加减。$V_{j,a}$ 至多是 10 个复数与精确二进有理数的乘积之和，给出 $80\rho$ 倍的余量。每次与计费列的复乘加 $64\rho$ 余量，各插值贡献累加给 $4\rho$ 乘当前模和的余量。各次逆变换误差按原来的 $g\rho$ 模上界计，再用基础轮单位类数平方根向上取整，以得到相应各矩的绝对余量。将这些余量同时加到旧表可能的低估量和高估量上。此后所有二次矩下界与条件划分均同 E273-middle.md。$p\le127$ 时，新增单素数模数 6 个，成对模数 135 个，格点误差合计的上界分别小于 $4.91\cdot10^{-12}$ 和 $4.62\cdot10^{-11}$。

以下命令接在 E273-middle.md 给出的基础表及条件矩计算之后运行。可用单线程代替两线程，改变的是分量求和顺序。

~~~sh
python3 extra_data.py --meta mpf11.meta --output extra13.dat --cutoff 10000000000000
g++ -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math -fopenmp extra_bound.cpp -o extra_bound
g++ -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math -DEXTRA_MARKS mid_dual_hist.cpp -o extra_dual_hist
EXTRA_DATA=extra13.dat ./extra_bound mid.dat mpf11.bin mex13 127 2
EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat medh13.bin 127 mdh11.bin
./mid_dual_pick mex13.bin medh13.bin medp13.bin
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11extracells.txt midpowers.txt midpowersB.txt mc11x.txt mc11p.txt --pulse mpf11.meta --dual mdh11.bin mdp11.bin --extra mex13.bin extra13.dat medh13.bin medp13.bin
~~~

extra_bound.cpp 还需 near_bound.cpp，mid_dual_hist.cpp 在 EXTRA_MARKS 模式下使用 extra_hist.hpp。新增下测度的计算独立于任何 GPU 实现。最终的 mid11extracells.txt 含公共余项的上界为

$$
0.0083520211018433 .
$$

它替换 mid11allcells.txt，不与后者相加。在此基础上，$10^{11}<qd\le10^{13}$ 且尚未直接测试的那些乘积仍可从通过 97 的基准扣减。

## 5. 扩展至 151 与整数命中不等式

继续使用相同的子测度 $\nu$，把其试除终点由 127 改为 151。其余原子仍用 97。这时新增单素数模数 11 个，成对模数 275 个。第 4 节两个绝对余量上界分别为 $9.0\cdot10^{-12}$ 和 $9.53\cdot10^{-11}$。

~~~sh
EXTRA_DATA=extra13.dat ./extra_bound mid.dat mex13.bin mex151 151 2
EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat medh151.bin 151 mdh11.bin
./mid_dual_pick mex151.bin medh151.bin medp151.bin
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11ext151cells.txt midpowers.txt midpowersB.txt mc11x.txt mc11p.txt --pulse mpf11.meta --dual mdh11.bin mdp11.bin --extra mex151.bin extra13.dat medh151.bin medp151.bin
~~~

这给出 $0.0083401455181303$。下面给出在相同矩表上继续改进的整数下界，也可直接略去上一组命令的最后两条。

采用 E273-middle.md 末节的 $R_*,L,S,S',A,B',h,\lambda,U,H$。在每个大组内固定 $\lambda>0,a\ge0$，细分组内分别取 $h\ge0$。置

$$
u=U(h),\qquad P(v)=h+\lambda v^2-uv,\qquad
 s=\left\lfloor\frac{u+\lambda}{2\lambda}\right\rfloor.
$$

对非负整数 $v$ 有 $P(v)\ge0$，且 $s$ 为整数最小点。定义

$$
D(v)=\begin{cases}0,&v\le s,\\ P(v)-P(s),&v>s.\end{cases}
$$

于是 $0\le D(v)\le P(v)$。差分 $D(v+1)-D(v)$ 非负且不减，故 $D(r+t)-D(r)\ge D(t)-D(0)=D(t)$。定义

$$
c_*=\frac1H\min_{j\ge1}\left\lfloor H\frac{1+a\binom j2+D(j)}{j}\right\rfloor,\qquad
 \alpha=\min\{c_*,U(h+L)-u\}.
$$

设每个被剔除的 $W$ 候选各命中 $j_i\ge1$ 次。则

$$
c_*S\le R_*+a\sum_i \binom{j_i}2+\sum_i D(j_i)
 \le R_*+aB'+D(S')
 \le R_*+aB'+P(S').
$$

第二步用了 $S=\sum_i j_i\le S'$ 和上述差分性质。$L>0$ 时 $A=S$，由这个不等式可知下式右侧不超过 $R_*$。因 $A\le S'$ 且 $\alpha+u\le U(h+L)$，任意 $L$ 下右侧又不超过 $L$，故

$$
\boxed{\ \min(R_*,L)\ \ge\ \alpha A+uS'-h-\lambda(S')^2-aB'\ }.
$$

计算 $c_*$ 时，$j\le s$ 一段最小化 $1/j+a(j-1)/2$，$a>0$ 时取 $\sqrt{2/a}$ 左右两个整数并限在 $[1,s]$，$a=0$ 取 $s$。$j>s$ 一段最小化

$$
\frac{1+h-P(s)}j+\left(\lambda+\frac a2\right)j-\frac a2-u.
$$

取 $\sqrt{(1+h-P(s))/(\lambda+a/2)}$ 左右两个整数并限在 $j\ge s+1$。这两次取整均由有理数的整数平方根完成。程序允许 $a=a(k/64)$，或另取 $a=0$，由 mid_dual_pick.cpp 和 dual_step.hpp 产生候选参数。候选的目标值不参与最后下界。实际的 $\alpha,u$ 和全部积分误差由 mid_dual_price.py 的 integral 选项以整数复算。

~~~sh
g++ -DSTRONGER -O3 -std=c++17 -march=native mid_dual_pick.cpp -o mid_integral_pick
./mid_integral_pick mpf11.bin mdh11.bin mdp11I.bin
./mid_integral_pick mex151.bin medh151.bin medp151I.bin
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11int151cells.txt midpowers.txt midpowersB.txt mc11x.txt mc11p.txt --pulse mpf11.meta --dual mdh11.bin mdp11I.bin integral --extra mex151.bin extra13.dat medh151.bin medp151I.bin integral
~~~

mid11int151cells.txt 含公共余项的合计上界为

$$
\boxed{0.0082716494759704}.
$$

这张表替换此前中段的整张表。它未计入一次幂 $qd\le10^{11}$。对于一次幂 $10^{11}<qd\le10^{13}$ 仍可扣除从试除 97 起的节省，但须除去 $q\le1009,\ qd\le10^{12}$ 已经直接试除的部分。对于更大的 $qd$，从 151 继续扣除是安全的。若 $q<2^{17/2}$，由于 $\nu$ 不含这样的计费素数，其 $qd>10^{13}$ 仍可以从 97 扣起。

## 6. 对 $q\ge5003$ 的改进

第 5 节的整数不等式还可作用到 E273-near.md 第 8 节的两张原始矩表上。保留原有的变换和误差界。这里 mid_dual_hist.cpp 加 HIGH_MARKS，表示从 near_fft.hpp 中调用原来的 Fourier 子测度，分别在 $x\le10^7$ 和 $x\le10^6$ 计算条件一阶矩，与两张原始表的平方矩截断点一致。每个组仍可在原来的两个下界、整数不等式和零之间取最大。为共用接口，high_dual.py 调用 near_price.py 时将逆向误差常数额外加了 20，故合计绝对余量分别小于

$$
10^{-12}\,(204,9971,50226),\qquad
 10^{-12}\,(488,6283,9722).
$$

其中最大逆向常数 $5626+20<6000$。

这些下界都估算经过固定试除的真实费用节省。对固定 $n,t$，随 $x\mid x'$ 增加，粗筛候选数和被试除剔除数均不减，因此节省 $\min(R_*,(y-t)_+)$ 不减。对每个 $x$，在所有偶约数的已证节省下界中取最大，再乘 $16/(77x)$。此传播也用于超过原来试除表的 $x$，直至 $10^{17}$。即使 $x>10^{10}$ 的基准上界改用全部 $D(x)$，也不影响该扣除，因为基准只增大。

在 E273-near.md 第 8 节的原始两个 _run.bin、.dat、.full 和 high32tail.out 生成后，可用下列命令复算。mid_integral_pick 的编译见第 5 节。

~~~sh
g++ -DHIGH_MARKS -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math mid_dual_hist.cpp -o high_dual_hist
./high_dual_hist high32.dat high32H.bin 127 10000000
./mid_integral_pick high32_run.bin high32H.bin high32I.bin
./high_dual_hist high32far.dat high32farH.bin 47 1000000
./mid_integral_pick high32far_run.bin high32farH.bin high32farI.bin
python3 high_dual.py
~~~

得到 high32intcells.txt，公共误差不变，合计以 $10^{-16}$ 为单位。

| 区间 | 96 格之和 | 公共余项 | 含公共余项 |
|---|---:|---:|---:|
| $5003\le q\le400000$ | 57754259207434 | 44357673869 | 57798616881303 |
| $q>400000$ | 1703041853536 | 327324483222 | 2030366336758 |
| 合计 | 59457301060970 | 371682157091 | 59828983218061 |

因此在相同的参数下，大素数上界改为 $\boxed{0.0059828983218061}$。这张表替换原来的 high32cells.txt。

## 7. $10^{13}$ 以上的直接扣除

本节只在 $103\le q\le359$ 的一次幂上工作。由第 2 节，所有这些原子原来至多试除到 97。因此在 $n=qd>10^{13}$ 时，仍能从 97 起算直接筛选收益。只保留下表中的乘积。

| 运行 | $q$ 范围 | $n$ 范围 | $\tau(d)$ 下限 |
|---|---|---|---:|
| A | $103$ 至 $151$ | $10^{13}<n\le10^{14}$ | 32 |
| B | $152$ 至 $241$ | $10^{13}<n\le10^{14}$ | 64 |
| C | $242$ 至 $359$ | $10^{13}<n\le4\cdot10^{13}$ | 64 |

far_coupon.cpp 沿用 mid_coupon.cpp 的整数权重、512 个偶光滑数和整除和变换。对通过 97 的候选继续试除到 997，当 $nu+1<2^{52}$ 时再做底数 2 的费马检验。因为 $nu+1\le 10^{14}\cdot19200+1<2^{61}$，所有乘积都能放入无符号 64 位整数。具体幂检验和权重累积的范围证明见 E273-middle.md。

程序按素数递增、每次加入一个素数幂枚举 $d$。设 $P_i$ 为第 $i$ 个可用的素数，$M(i,k)$ 为用 $P_i$ 及其后素数构成、约数个数至少 $k$ 的最小正整数。超过 $10^{15}$ 的值和不可能的值均记作 $10^{15}+1$。于是

$$
M(i,1)=1,\qquad
 M(i,k)=\min_{e\ge0}P_i^e M(i+1,\lceil k/(e+1)\rceil).
$$

当前乘积为 $n$、约数因子累计为 $s$、给定下限为 $K$ 时，若
$nM(i,\lceil K/s\rceil)$ 已超过上限，即可跳过该分支。预处理此下界时忽略了 $P_i<q$ 这一附加限制，故不会跳过真正可行的乘积。即使少保留某些乘积，少扣的收益也只会放宽结论。

~~~sh
g++ -O3 -std=c++17 -march=native far_coupon.cpp -o far_coupon
./far_coupon mid.params 103 151 10000000000000 100000000000000 997 19200 1 fc13A.txt 32
./far_coupon mid.params 152 241 10000000000000 100000000000000 997 19200 1 fc13B.txt 64
./far_coupon mid.params 242 359 10000000000000 40000000000000 997 19200 1 fc13C.txt 64
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11int151farcells.txt midpowers.txt midpowersB.txt mc11x.txt mc11p.txt fc13A.txt fc13B.txt fc13C.txt --pulse mpf11.meta --dual mdh11.bin mdp11I.bin integral --extra mex151.bin extra13.dat medh151.bin medp151I.bin integral
~~~

A、B、C 三段分别保留 13150987、61776094、53843010 个乘积。经整除关系延拓，三段的节省下界之和超过 $0.0000233846334243$。mid11int151farcells.txt 的总上界含公共误差为

$$
\boxed{0.0082482648425458}.
$$

这张表替换第 5 节的中间结果，仍可扣除 $10^{11}<qd\le10^{13}$ 内未覆盖的直接筛选。若 $qd>10^{13}$ 上继续计算，则必须扣除本节所列的这些乘积，或从第 5 节尚未包括本节收益的表重新合并。

## 8. 大区间直接筛选的末端系数下界

这一节提供另一种可选的快速下界，未用于第 7 节。沿用 E273-middle.md 的 $H_d=P_d$ 和 $A_{p,e}$。当 $p\nmid d$ 时写 $a=[z^0]A_{p,0}$，并令
$T=A_{p,1}/a=\sum_{i=1}^4 t_i z^i$，则 $A_{p,0}=a(1+T)$。以下对截断至 23 次的形式幂级数逐个系数比较。由于 $H_{dp}(1+T)=H_d T$，

$$
H_{dp}=H_d(T-T^2)+H_{dp}T^2\ \ge\ H_d(T-T^2).
$$

设已有 $h_j^-\le[z^j]H_d\le h_j^+$ 和 $L=\max_j h_j^+$，负下标取零。对 $k\ge2$，有

$$
[z^k]H_{dp}\ \ge\
 \left[t_1 h_{k-1}^--(t_1^2-t_2)_+h_{k-2}^+
 -(T(1)^2-t_1^2)L\right]_+.
$$

因为只需从 $T^2$ 中扣掉三次及以上项的总质量乘 $L$。在 $k=1$ 只取 $t_1h_0^-$，在 $k=0$ 取零。fast_end.hpp 以 $2^{-58}$ 为单位，对 $t_1$ 分别产生上下端点，对 $T(1)$ 取上端点，对 $t_2$ 取下端点；两个负系数因而都有上界。所有乘法在 128 位无符号整数上计算，最后的正部和向下取整保持同一方向。

gpu_fast.cpp 包含上级目录 gpu273.cpp，使用同一设备函数和结果格式。从前缀乘积 $n=qd$ 出发准备加入素数 $p$，若 $np\le R<np^2$，则此后对于所有 $s\ge p$ 满足 $ns\le R$，只能再加入这一个素数的一次幂。于是这一整段只需要为 $H_{ds}$ 生成下界，直接利用上式，不再做形式幂级数除法。结合第 7 节的 $M(i,k)$，可以用两个端点筛选 $\tau(d)$ 的范围。这里 $d$ 总是除掉计费素数 $q$ 后的部分。若 $\tau(d)$ 的上限为 $D$，下一素数的幂为 $e$，则 $(e+1)\tau(d)>D$ 时可中止该素数的幂递增。对 $103\le q,\ qd\le10^{14}$，因 $d\le10^{12}$ 且所有素因子至少为 13，默认上限 4096 足够。

从上一级目录编译，沿用 NX=1024、WARPS=4 的设备文件。
~~~sh
g++ -std=c++17 -O3 -march=native -DNX=1024 classical/gpu_fast.cpp -L/usr/lib/wsl/lib -lcuda -o classical/gpu_taufast
~~~
调用参数依次为 $q$ 下限和上限、$n$ 开区间下限和闭区间上限、费马检验所用的偶光滑数个数、试除终点、调试计数上限、调试开关、输出文件、步长、批大小、原试除终点、$\tau(d)$ 下限和上限。用于证明时调试计数上限和开关均取零，步长取一。原试除终点可选 97 或 151，必须遵守第 5、7 节的分段条件。任何抽样或限行测试只用于运行时间或选区估算。

### 计算区域的选择

far_commands.txt 末尾 A 至 L 是针对 $q\ge367$ 的可选命令，参数中的 $\tau(d)$ 上下限均包含端点，$n$ 下限严格、上限非严格。命令中的下限 360 与 367 选出相同的素数。这十二项互不重合，与第 7 节的 $q\le359$ 区间及原来 $n\le10^{13}$ 的两项 GPU 筛选也都互不重合。每个命令保守地从 151 继续试除。far_commands.txt 开头的收益是事前粗估，来自 far_sample.cpp 的分层随机样本，不能用作任何证明中的数字。只有未抽样、没有调试行数限制且已经完整运行的结果才可合并。

预计优先考虑 $360\le q\le1009,\ 10^{13}<n\le2\cdot10^{13},\ \tau(d)\ge32$。计数程序给出 615746078 个乘积。另在其中 $q\le509$ 的部分，用 gpu_fast.cpp 的 FAST_ONLY 模式单独跑完系数生成，得到 113901122 个乘积，与分支计数器对应部分相符。FAST_ONLY 只测量主机处理速度和选区大小，不产生筛选收益。
