# Erdős 273 的混合轮筛二次矩

本节仅改变 E273-near.md 中 $5003\le q\le400000$ 及 $X\le10^7$ 的附加试除收益。保留原有的 $W=1155$、$g=105$、阈值分组、试除至 127 和全部权重及误差。这里的改进不更换任何实际试除终点。

## 1. 逐个素数选择计数轮

记 $C_p,C'_p$ 为试除素数 $p$ 对通过 $W,g$ 的候选的命中数，$D_p=C'_p-C_p$。原来的 $S=\sum C_p$ 不变。取截断素数 $a\le127$，使用

$$
S_a=\sum_{p\le a} C_p + \sum_{p>a} C'_p .
$$

对每个候选 $u$，令 $h_u$ 表示在 $S_a$ 中被计入的命中次数，令 $B_a=\sum_u\binom{h_u}2$。于是 $S\le S_a\le S'$，且 $B_a$ 仍不小于通过 $W$ 的候选的碰撞对数。在 $L>0$ 时置 $A_a=S$，在 $L=0$ 时置 $A_a=S_a$。E273-near.md 第 4 节的两种下界及 E273-extra.md 第 5 节的整数下界只用到这两条性质，故把 $S',B',A$ 统一替换为 $S_a,B_a,A_a$ 后仍然成立。组标号 $\lfloor 8t/m\rfloor$ 保持不变，用的仍是通过 $g$ 的候选个数 $m$。

## 2. 增量重算

按递增素数依次把计数轮从 $g$ 改成 $W$。处理当前素数 $a$ 时，$p<a$ 的项已用 $W$，$p>a$ 仍用 $g$。相邻两次的总命中数减少 $D_a$，故平方矩的逐点减少量为

$$
(C'_a)^2-C_a^2
     +2\sum_{b<a}D_a C_b
     +2\sum_{b>a}D_a C'_b.
$$

记 $C'_{ab},C_{ab}$ 为通过 $g,W$ 且同时命中 $a,b$ 的候选个数。成对命中数减少量为

$$
\sum_{b>a}(C'_{ab}-C_{ab}).
$$

这是因为一对相异素数的共同命中恰在较小素数改用 $W$ 时去掉未过 11 的候选。两个公式对应的积分在每个大组中都可单独计算。其余所需的减少量为 $D_a,\ \mathbf1_{L=0}D_a,\ LD_a$，以及成对命中减少量乘 $(m-t)/m$。

## 3. 模数与整除变换

在模 $g$ 的单位坐标固定时，令 $x(u)$ 表示使 $11\mid nu+1$ 的模 11 的单位坐标。若 $11\mid u$，它不存在，否则它唯一。角坐标以模 $g$ 为最低的 48 个位置，模 11 的分量乘 48。hybrid_bound.cpp 使用与原程序相同的离散对数坐标，并直接检查代表元。

对角项使用模 $Wa$。对通过 $g$ 的有序偶约数对 $u,v$，两个模 $a$ 的命中条件必须一致。此时允许的模 11 位置取 $x(u),x(v)$ 中存在者的并集。取并集表达至少一项未通过 11，重合时只加一次。这正是 $(C'_a)^2-C_a^2$。对于模 $Wab$ 的非对角项，要求 $a\mid nu+1,\ b\mid nv+1$，并要求 $x(u)$ 存在。当 $b<a$ 时，还要 $x(v)$ 不存在或 $x(u)\ne x(v)$，以便第二项通过 $W$。当 $b>a$ 时无需此限制。成对重复命中用同一 $u$，且只在 $b>a$ 计入。

所有正贡献先归到 $\mathrm{lcm}(u,v)$，再按 2、3、5、7、11 的方向各作整除和变换。用于整数下界的细分组的一阶积分由 mid_dual_hist.cpp 单独重算，在 $p\le a$ 时直接采用通过 $W$ 的命中数。原来的 $E1$ 不动。辅助参数选择时，为更新原始近似矩而做的二进浮点减法不参加证书。

## 4. 修正量的误差

由于新增修正量非负，先按 E273-near.md 第 6、8 节的变换规则给出每个角格点的误差。计入所有新模数的余量时，使用 $W$ 的 480 个单位类，故平方根因子上取到 22。每处理一个素数 $a$，单模数为 $Wa$，非对角模数为所有 $Wab,\ b\ne a$。相同模数若交换试除次序重算，按两次独立计入上界。

在每个 $X=x$ 令 $d=D(x)$，当 $t\ge d$ 时相应积分为零。在其余格点上把前述单模数及双模数余量分别相加为 $e,f$。则 $EA,ES'$ 的减少量均可用 $de$ 作绝对误差，$E(LS')$ 的减少量可用 $d^2e$，成对命中及带 $(m-t)/m$ 因子的成对命中可用 $df$，平方矩可用 $2d^2(e+f)$。最后一个界允许每个有序对在对角项出现两个角位置，非对角项则需乘 2。这个估计也可直接按三角不等式逐候选或逐有序对相加得到。

所有浮点正项先向所需方向各放宽 $10^{-9}$ 并转为有理数，随后再计入角格误差。减少量的下端点用于修正原来的上端点，上端点用于修正原来的下端点。原首矩、平方矩的方向按 E273-near.md 取值。细分组中的 $ES_a,EA_a$ 直接使用原来的单模数误差。每大组可在使用原来 $S'$ 的下界和使用 $S_a$ 的新下界之间取较大者，因为二者都估算同一真实节省。

## 5. 对 $q\ge5003$ 的复算

先按 E273-extra.md 第 6 节得到 high32intcells.txt 和各输入文件。以下例子只修正试除素数 13。

~~~sh
g++ -O3 -std=c++17 -march=native -fopenmp -ffp-contract=off -fno-fast-math hybrid_bound.cpp -o hybrid_bound
g++ -DHIGH_MARKS -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math mid_dual_hist.cpp -o hybrid_hist
./hybrid_bound high32.dat hx13.bin 10000000 127 13 2
./hybrid_hist high32.dat hx13H.bin 127 10000000 13
python3 hybrid_price.py 13 --probe
./mid_integral_pick hx13proposal.bin hx13H.bin hx13I.bin
python3 hybrid_price.py 13
~~~

参数 --probe 生成辅助的近似矩供参数搜索使用。最后一条命令才读取原矩及修正量的上下端点，实际证书从头按有理数计算。hx13cells.txt 含公共误差的总上界为 $0.0059167105732219$。此时新计入的 $Wa$ 模数 1 个，非对角模数 25 个，其绝对余量合计分别低于 $2.47\cdot10^{-10}$ 和 $1.07\cdot10^{-8}$。

对于三个试除素数 $13,17,19$，保留 hx13.bin，其余文件按以下命令生成。也可以每个增量各用单线程。

~~~sh
./hybrid_bound high32.dat hx17.bin 10000000 127 17 1
./hybrid_bound high32.dat hx19.bin 10000000 127 19 1
./hybrid_hist high32.dat hx19H.bin 127 10000000 19
python3 hybrid_price.py 19 --probe
./mid_integral_pick hx19proposal.bin hx19H.bin hx19I.bin
python3 hybrid_price.py 19
~~~

新计入的模数分别为 3 个及 75 个。绝对余量合计分别低于 $7.77\cdot10^{-10}$ 和 $3.30\cdot10^{-8}$。hx19cells.txt 中 96 个格的上界之和为 $57867230301235\cdot10^{-16}$，公共误差为 $371682157091\cdot10^{-16}$，因此总上界为

$$
\boxed{0.0058238912458326}.
$$

这张表替换 high32intcells.txt 或 hx13cells.txt。这里没有改变 $q>400000$ 的表。

## 6. 对 $103\le q\le5002$ 的适配

这一节从 E273-extra.md 第 7 节出发。仍然只对未改变的那批候选计算收益，实际的筛选起点与终点不变。本节将 $X\le10^6$ 时的计数轮改为第 1 节的混合轮。每个 $a\le97$ 的修正分两部分计算。

1. $b\le97$ 时含对角项。使用 E273-middle.md 的子测度 $\mu$，以 $Wa,Wab$ 为模数，按整数区间递推。此处 $a,b<103$ 保证每个计费素数 $q$ 在所用乘法群中可逆。
2. $101\le b\le151$ 时只含非对角项。使用 E273-extra.md 的子测度 $\nu$，按其 Fourier 递推在模 $Wab$ 上计算。这次角坐标顺序为 $W,a,b$，与 $b,a$ 的顺序互换不影响离散对数运算或误差常数。

两部分均在原来的全部模数中有对应项。把减少量直接相加，是因为在 $\mu-\nu$ 上本来没有 $b>97$ 的试除，在 $\nu$ 上则含所有试除。对一阶矩的改动只用第一部分，新增试除 $b>97$ 的一阶矩仍用原计数轮。对第一部分用 mid_errors.py 的原始整数误差递推，基础单位类个数此时取 480，双模数按有序对列出，允许同一模数有多个独立的误差预算。第二部分用 extra_errors.py，基础单位类平方根向上取到 22。上端点用低估余量，下端点用高估余量。两者分别代入第 4 节的误差式。

~~~sh
g++ -DHYBRID_PULSE -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math -fopenmp hybrid_bound.cpp -o hybrid_pulse
g++ -DHYBRID_EXTRA -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math -fopenmp hybrid_bound.cpp -o hybrid_extra
g++ -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math mid_dual_hist.cpp -o hybrid_mid_hist
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh13.meta ./hybrid_pulse mid.dat mh13.bin 1000000 151 13 1
EXTRA_DATA=extra13.dat ./hybrid_extra mid.dat me13.bin 1000000 151 13 1
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh13H.meta ./hybrid_mid_hist mid.dat mh13H0.bin 97 13
EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat mh13H.bin 151 mh13H0.bin
python3 hybrid_mid.py 13 --probe
./mid_integral_pick mh13proposal.bin mh13H.bin mh13I.bin
python3 hybrid_mid.py 13
~~~

试除素数 13 改用 $W$ 时，第一部分单模数、双模数的高估余量合计分别低于 $1.56\cdot10^{-8}$ 和 $1.12\cdot10^{-8}$，低估余量分别低于 $2.37\cdot10^{-10}$ 和 $4.50\cdot10^{-9}$。第二部分双模数的绝对余量合计低于 $1.02\cdot10^{-11}$。mh13cells.txt 含原来的公共余项，合计为

$$
\boxed{0.0081804652067978}.
$$

它替换 mid11int151farcells.txt，仍含 E273-extra.md 第 7 节的三段直接筛选，不包含上级目录的两次 GPU 结果。

## 7. 合并复算入口

run_tail_tables.sh 汇总了上述命令。使用 Linux 或 WSL 的 x86-64 环境、GCC、Python 3.10 以上和 NumPy。中段代码使用 AVX-512F、AVX-512DQ 和 AVX-512IFMA。工作目录的上一级还应有 screen273.hpp。脚本在所在目录生成同名的中间表及结果，宜在独立工作副本内运行。无需 GPU。

~~~sh
bash run_tail_tables.sh both 19 13
~~~

该命令依次生成 hx19cells.txt 和 mh13cells.txt。首个参数可改为 high 或 middle，分别计算两部分。第二个参数指定高段最后一个改用 $W$ 的试除素数，第三个参数指定中段最后一个改用 $W$ 的试除素数。先后次序只影响计算耗时。对于已生成原始矩表的工作副本，high-hybrid 与 middle-hybrid 两个模式仅更新相应的混合轮结果。命令清单中的最优化只是产生参数，浮点并行加法次序、编译器及最优化时的选择可能导致最后若干位略有变化，应以各自的整数输出为准。

## 8. 进一步的截断点

在 hx19.bin 已有时，进一步把 23 的计算改用 $W$，其余规则相同。

~~~sh
./hybrid_bound high32.dat hx23.bin 10000000 127 23 1
./hybrid_hist high32.dat hx23H.bin 127 10000000 23
python3 hybrid_price.py 23 --probe
./mid_integral_pick hx23proposal.bin hx23H.bin hx23I.bin
python3 hybrid_price.py 23
~~~

单模数、双模数的误差合计分别低于 $1.06\cdot10^{-9}$ 和 $4.43\cdot10^{-8}$。hx23cells.txt 含 96 格之和 $57517362112240\cdot10^{-16}$ 和公共误差 $371682157091\cdot10^{-16}$，总上界为 $\boxed{0.0057889044269331}$。这张表替换 hx19cells.txt。

中段继续把 17 改用 $W$。保留 mh13.bin、me13.bin。

~~~sh
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh17.meta ./hybrid_pulse mid.dat mh17.bin 1000000 151 17 1
EXTRA_DATA=extra13.dat ./hybrid_extra mid.dat me17.bin 1000000 151 17 1
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh17H.meta ./hybrid_mid_hist mid.dat mh17H0.bin 97 17
EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat mh17H.bin 151 mh17H0.bin
python3 hybrid_mid.py 17 --probe
./mid_integral_pick mh17proposal.bin mh17H.bin mh17I.bin
python3 hybrid_mid.py 17
~~~

此时第一部分单模数、双模数的低估余量合计分别低于 $4.74\cdot10^{-10},9.00\cdot10^{-9}$，高估余量合计分别低于 $3.11\cdot10^{-8},2.06\cdot10^{-8}$。第二部分双模数的绝对余量合计低于 $2.11\cdot10^{-11}$。mh17cells.txt 的上界含公共余项为 $\boxed{0.0081258559849747}$。这张表替换 mh13cells.txt。使用第 7 节的一体化命令时，参数取 both 23 17。

## 9. 对高段的直接筛选

本节再考虑 $5003\le q\le20000$ 的一次幂 $n=qd\le10^9$，且 $d$ 只用 $13\le p<q$ 中的素数。因为计费素数 $q$ 大于 127，原有试除到 127 容许对每个乘积做进一步的直接筛选。令 $Y_n^0$ 为通过 127 的偶约数计数，$Y_n^1$ 为再通过 997 和底数 2 的费马检验的计数。对固定 $x$ 和候选 $n$ 定义

$$
L_n(v)=(Y_n^0(x)-v)_+-(Y_n^1(x)-v)_+
 =\min\{Y_n^0(x)-Y_n^1(x),(Y_n^0(x)-v)_+\}.
$$

该量非负且随 $v$ 不增。先前的高段上界实际上对全部一次幂按通过 127 收费。试除子测度仅用于证明节省，不限制其余候选使用相同筛法。阈值格点插值后的原基准也上界未插值的 $f_v(Y_n^0)$。

高段原采用增广的 $T_{\le r}$，其中计费素数 $q\le r$，令 $J_{\le r}$ 为其随机总次数。对较短的 $T_{<q}$ 取同一组随机变量，其次数 $J_{<q}\le J_{\le r}$，且其约数均被计入增广乘积。故未插值的实际节省有下界

$$
\frac{\gamma_q}q E\sum_{\substack{d\mid T_{<q}\\qd\le10^9}}
 L_{qd}\bigl(\delta_q(q-1)2^{-J_{<q}}\bigr).
$$

这里没有引入额外的零秩概率。若为较短前缀另外计算阈值，必须利用这一处的单调性，不能直接把较短前缀的角质量看作增广质量的逐项下界。

high_coupon.cpp 依照 E273-middle.md 的多项式公式，延长计费素数范围，仍以 23 为次数上限，每一秩上限为 13。对 $Y_n^0,Y_n^1$ 的整数性应用相邻整数的精确插值，费用权重下端点按 $2^{-58}$ 格计算。筛选和费马检验复用 mid_coupon.cpp。已计算的 $x$ 若是 $X$ 的约数，则在该 $x$ 下的节省仍是 $X$ 下节省的下界。故高段可直接按各格从原表扣去经整除关系延拓的量，负结果截为零，公共余项不变。具体在 high_discount.py 中执行。

~~~sh
g++ -O3 -std=c++17 -march=native high_coupon.cpp -o high_coupon
./high_coupon high32.params 5003 20000 5002 1000000000 997 19200 1 hc9.txt
python3 high_discount.py hx23cells.txt hx23c9cells.txt hc9.txt
~~~

本次共 18649486 个乘积，其中 512 个偶光滑数上的收益经整除关系延拓后超过 $0.0000697544304709$。hx23c9cells.txt 替换 hx23cells.txt，含公共余项总上界为 $\boxed{0.0057191499964670}$。

### 扩大偶约数范围

同样利用第 9 节的单调性，将可直接试验的偶光滑数增加至 2048 个，上限为 1108800，并在 $5003\le q\le10000$ 上把 $n$ 的范围进一步延至 $4\cdot10^9$。最大偶约数个数为 216，故打包成两个 8 位整数累加时仍不会发生低字节向高字节的进位。最高检验数

$$
4\cdot10^9\cdot1108800+1=4435200000000001<2^{52}
$$

仍小于原有的费马检验上限。高段先前的 hc9.txt 与扩大范围的第一项重合，不应重复扣除。

~~~sh
g++ -DHIGH_WIDE -O3 -std=c++17 -march=native high_coupon.cpp -o high_wide
./high_wide high32.params 5003 20000 5002 1000000000 997 1108800 1 hcw9.txt
./high_wide high32.params 5003 10000 1000000000 4000000000 997 1108800 1 hcw4b.txt
python3 high_discount.py hx23cells.txt hx23widecells.txt hcw9.txt hcw4b.txt
~~~

第一段 18649486 个乘积，第二段 21188664 个乘积。两项对 $X\le10^{17}$ 延拓后的收益分别超过 $0.0001667647130617$ 和 $0.0000421767405288$。hx23widecells.txt 在计入公共误差后的上界为

$$
\boxed{0.0055799629733473}.
$$

这张表整体替换 hx23c9cells.txt。在第 7 节中使用 both 或 high 模式时，程序已包含这里的两次高段直接筛选。仅重新计算指定混合轮的 high-hybrid 模式仍须自行运行最后一条 high_discount.py 命令。

这里使用 mid_coupon.cpp 的 fermat_batch。记 $m=nu+1$ 和 $R=2^{52}$。与 E273-middle.md 的高次幂版本不同，平方后的值每次都先减去可能的 $m$，遇到指数位 1 时再倍增并再次减去可能的 $m$。因此每轮开始时 $0\le x<m$，此时 $x^2<mR$，正确性只要求 $m<R$。式 $m+\lfloor x^2/R\rfloor-\lfloor bm/R\rfloor$ 中 $b=x^2m^{-1}\bmod R$，该值属于 $(0,2m)$，也小于 $2^{53}$。保存到完整 64 位累加器后再作无符号减法，所有乘数均小于 $R$。依照每行的全部阈值质量，用 $Y=216$ 时的原费用作为这行任一偶光滑数的扣减上界。两次运行该值的总和均小于 $20\cdot 2^{58}<2^{64}$，代码用无符号 128 位检查总量。

### 可选的更大范围

high_gpu.cpp 为独立的主机变体，仅适用于 $5003\le q\le20000,\ 10^9<n\le10^{11}$。若 $q\le10000$，还要求 $n>4\cdot10^9$。它复用上级目录 gpu273.cpp 的计数与试除设备程序，以 127 为原筛终点，用 high_schedule.hpp 延长参数，并在最后一个素因子上使用 E273-extra.md 第 8 节的下界。计费式和支撑均同第 9 节，当前表未计入此项。

若需复算，在上级目录先按 E273-额外筛选.md 生成 2048 × 4 配置的设备程序文件。下方是一个可独立选择的区间，只有在完成未截断、未抽样的计算后才可把输出追加到 high_discount.py 的参数。下列命令中设置最后行数上限为正数时，仅进行调试，不生成证明表。

~~~sh
g++ -O3 -std=c++17 -march=native -DNX=2048 classical/high_gpu.cpp -L/usr/lib/wsl/lib -lcuda -o classical/high_gpu
./classical/high_gpu 5003 10000 4000000000 100000000000 2048 997 1024 1 classical/hctest.txt
./classical/high_gpu 5003 10000 4000000000 100000000000 2048 997 0 0 classical/hcgpu.txt
~~~

设备的费马检验允许 $m<2^{62}$。此处 $2\cdot10^9<m\le1108800\cdot10^{11}+1<2^{62}$，故 $2^{64}/m<9.23\cdot10^9$。binary64 的转换及除法舍入误差之和小于 1，原来的一次校正足够。主机端对每一行检查质量小于 $2^{32}$，另对全部行的累计质量乘 224 检查小于 $2^{64}$。因此即使某行的全部质量都集中于一个格点，设备整数累加也不溢出。

## 10. 较深的两次混合轮

中段在第 8 节基础上把试除素数 19 也改用 $W$。仍保留更小素数的改动，并使用相同误差递推。第一部分单、双模数的低估余量合计分别小于 $7.10\cdot10^{-10}$ 和 $1.35\cdot10^{-8}$，高估余量分别小于 $4.67\cdot10^{-8}$ 和 $2.91\cdot10^{-8}$。第二部分误差合计小于 $3.16\cdot10^{-11}$。mh19cells.txt 的整表上界为

$$
\boxed{0.0080787375641385}.
$$

这张表替换 mh17cells.txt。其余直接筛选可扣的范围未改变。

~~~sh
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh19.meta ./hybrid_pulse mid.dat mh19.bin 1000000 151 19 1
EXTRA_DATA=extra13.dat ./hybrid_extra mid.dat me19.bin 1000000 151 19 1
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh19H.meta ./hybrid_mid_hist mid.dat mh19H0.bin 97 19
EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat mh19H.bin 151 mh19H0.bin
python3 hybrid_mid.py 19 --probe
./mid_integral_pick mh19proposal.bin mh19H.bin mh19I.bin
python3 hybrid_mid.py 19
~~~

高段在第 8 节基础上把 29 改用 $W$，再用第 9 节的扩大范围扣减。

~~~sh
./hybrid_bound high32.dat hx29.bin 10000000 127 29 1
./hybrid_hist high32.dat hx29H.bin 127 10000000 29
python3 hybrid_price.py 29 --probe
./mid_integral_pick hx29proposal.bin hx29H.bin hx29I.bin
python3 hybrid_price.py 29
python3 high_discount.py hx29cells.txt hx29widecells.txt hcw9.txt hcw4b.txt
~~~

高段单模数、双模数误差合计分别低于 $1.32\cdot10^{-9}$、$5.54\cdot10^{-8}$。hx29cells.txt 含公共余项的整表上界为 $0.0057613484728066$，再计入两段扣减的 hx29widecells.txt 为

$$
\boxed{0.0055524070192208}.
$$

这张表整体替换 hx23widecells.txt。在第 7 节的一体化脚本中使用 both 29 19 即可生成本节表格。JSP_TMP_OUT 可选为已经存在的专用临时目录，混合轮中间二进制数组在该目录生成；未设置时仍在当前目录生成。其他基础数组在当前目录生成，完整复算应把工作副本放在有足够可用空间的盘上。

## 11. 高段的设备端扣减

在第 9 节所列主机程序和设备程序基础上加入两个互斥区间。第一项为 $5003\le q\le10000$，$4\cdot10^9<n\le10^{11}$，第二项为 $10007\le q\le20000$，$10^9<n\le4\cdot10^9$。它们分别接在 hcw4b.txt 与 hcw9.txt 的对应上界之后。在上级目录执行

~~~sh
./classical/high_gpu 5003 10000 4000000000 100000000000 2048 997 0 0 classical/hcgpu.txt
./classical/high_gpu 10007 20000 1000000000 4000000000 2048 997 0 0 classical/hdgpu.txt
cd classical
python3 high_discount.py hx29widecells.txt hx29gpucells.txt hcgpu.txt hdgpu.txt
~~~

两项分别完整处理 411509082 和 25334436 个乘积。延拓后节省下界分别大于 $0.0001251719266982$ 和 $0.0000138511176346$。合成表 hx29gpucells.txt 含公共误差在内的总上界为

$$
\boxed{0.0054133839748930}.
$$

若中段改用设备程序替代 E273-extra.md 第 7 节的三段 CPU 计算，须先去掉原表这三笔节省。可在 mid_cells.py 的 extras 中不加入 fc13A.txt、fc13B.txt、fc13C.txt，或使用 mid_strip.py 在旧表上回加。原算法以 $Q=10^{25}$ 为单位，每个偶光滑数上的该笔节省为某整数 $z$，与其他节省一起除以 $x$ 向下取整。对整数 $b\ge0$，

$$
\lfloor(b+z)/x\rfloor-\lfloor b/x\rfloor\le\lceil z/x\rceil.
$$

故按同一原文件和整除方向重新算出 $z$，向上取整后回加，并在每格转换到 $10^{16}$ 格时再向上取整，就可得到移除这三项的上界。
