# Erdős 273 中间素数区间的分割估计

本节使用 E273-near.md 第 1、4、5、6 节中的约数计数舍入与角向矩。对 $13\le p\le101$ 保留 Pérez Note 8 的参数，在 $103\le p\le5002$ 取 $\delta_p=0.32$。这里每个 $q$ 使用它自己的完整前缀 $T=\prod_{13\le p<q}p^{T_p}$，没有向右增广。

设 $h=\delta_q(q-1)$，$t=h/\tau(T)$，$M=M_q$，记 $Y_n$ 为 $2\mid u\mid X$ 中 $nu+1$ 为素数的个数，$f_t(y)=(y-t)_+$。
对前端的近端指标集 $A_q(T)=\{d\mid T:qd\le M\}$，可直接保留

$$
\frac{\gamma_q}{q}\left(\sum_{d\in A_q(T)}Y_{qd} - |A_q(T)|t\right)_+
$$

或其进一步拆分。本文件只计算余下的

$$
\sum_{103\le q\le5002}\gamma_q E\left[
 \frac1q\sum_{d\mid T,\,qd>M}f_t(Y_{qd})
 +\sum_{a\ge2}q^{-a}\sum_{d\mid T}f_t(Y_{q^a d})\right].
$$

在这个余项内引入随机 $J$，用 $E[f_{h2^{-J}}(Y_n)\mid T]$ 上界 $f_t(Y_n)$。这个替换只在远端发生，近端无需使用同一舍入，也不能重复使用已经分配给远端的阈值。

## 基准上界

mid_base.cpp 先使用 $W=1155$ 粗筛。只保留 $T_p\le13,\ J\le23,\ q^a\le10^{15}$。在各个 $p$ 更新时，对 $e=T_p$ 和次数 $j=J_p$，把概率乘以 $P(J_p=j\mid e)$ 并分别将每个角坐标 $v$ 移到 $vp^b\bmod W$（$0\le b\le e$）。在处理 $p=q$ 以前先输出当前 $q$ 的计费，角坐标移到 $q^a v\bmod W$，乘 $\gamma_q/q^a$，并对阈值 $h2^{-J}$ 插值到相邻整数。因为候选个数是整数，此处插值是恒等式。所有正量以 $F=2^{58}$ 计，向下取整。

记 $B_{i,s}$ 为这样计算的全部一次幂质量，$B'_{i,s}$ 为高次幂质量。未计入的总质量用

$$
\sum_q\frac{\gamma_q}{q-1}\prod_{13\le p<q}
 \left(1+\frac{\gamma_p}{p-1}\right)
 -\sum_{i,s}(B_{i,s}+B'_{i,s})
$$

的向上端点计算，统一乘 $77/32$ 即覆盖全部遗漏费用。

为了除去 $qd\le M$，对每个固定的 $d$ 取概率生成多项式

$$
A_{p,b}(z)=\sum_{e=b}^{13}P(T_p=e)E[z^{J_p}\mid e],\qquad
 P_d(z)=\prod_{13\le p<q} A_{p,v_p(d)}(z).
$$

每个 $A_{p,b}$ 次数至多四。从 $d=1$ 开始，按最小素因子递增枚举 $qd\le M$。加上一个新素因子的幂 $p^b$ 时，先除去 $A_{p,0}$，再乘 $A_{p,b}$。除法对次数递增递推，并在减项与除数处使用相反方向的端点。若 $P=A_{p,0}Q$，则

$$
Q_k=\frac{P_k-\sum_{1\le j\le \min(k,4)} [z^j] A_{p,0}\,Q_{k-j}}
 {[z^0] A_{p,0}} .
$$

所有真系数非负，所以向下端点可以截到零。这给出 $P\{d\mid T,\ J=k\}$ 在所保留秩的交集上的下端点。乘上一次幂计费及两个插值系数，合并到角位置 $qd\bmod W$，得到近端质量下界 $D_{i,s}$。最终用 $(B_{i,s}-D_{i,s})_++B'_{i,s}$ 计费，并保留原来的全部遗漏余项。即使两组下界的舍入来源不同，该操作方向仍正确。

mid_price.py 在先导算例 $M=3\cdot10^8$ 得到首轮粗筛结果。全部一次幂的数值为 $0.16892283432635$，扣除近端的 $7558882$ 个乘积后为 $0.03956762599371$，高次幂为 $0.00065237664951$。附加遗漏费用后，余项上界为 $0.0402200029377557$。

## 先导算例的试除下测度

mid_data.py 仅保留前缀 $13\le p<103$ 的 Fourier 对数因子。自 103 起按给定阈值分段，给定 $q$ 所在段时只允许**此前各段**至多有一个秩等于一，其余秩全为零。当前段中 $q$ 之前的秩也必须为零。于是先计费，再更新该段生成多项式。全零权重仍乘到这一段末尾，后加因子均不大于一，产生下测度。阈值通过 16 时仍用相邻整数的精确插值，较大的阈值直接上取到当前两格中的较大端点。真实节省量 $f_t(y)-f_t(z)$ 对 $y\ge z$ 随 $t$ 非增，所以这样减弱试除不会导致多扣。

为从这套下测度中除去近端，mid_small.cpp 使用独立的一次正系数递推。在 $p<103$ 的前缀，从上一节的 $A_{p,b}$ 中除去 $P(T_p=0)$。此前的每个分段内未强制指定因子时，固定约数的多项式是
$1+z\sum_p(\alpha_p+\beta_p)$，选取某个 $p$ 时则换成 $z(\alpha_p+\beta_p)$。
不允许一段选取两个素数。最后乘以该段末尾的全零权重和当前 $q$ 的两项插值权重。递推的下端点储存为 $qd$ 及整数阈值上的稀疏质量。在每个试除模数上，从完整角质量中减去同一个下端点。这样产生的近端残留质量由上下端点之差的总和控制，乘 $77/32$ 列入公共余项。

在近似角质量上减去非负精确稀疏量后，再将各分量截到非负。精确剩余量非负，此截断不增大误差。稀疏量的整数转 binary64 与减法只增加至多 $4u$ 倍完整角质量二范数的误差，已在逆变换误差常数的预留中。因现在先计费再更新，而第 6 节的误差递推仍按先更新再计费，所用的模和绝对误差上界只能增大。对逐个 $X$ 应用相同试除二阶矩估计。最后的直接试除可从相同的试除终点开始作进一步改进。

## 大截断点下的区间递推

下面的算法另行计算整个余项，与先导算例不叠加。取 $M_q=10^{11}$，也允许按 $q$ 分段的、关于 $q$ 不增的 $M_q$。

把素数 $13\le p<5003$ 按升序排列，以 $p_i$ 表示。对固定的 $d$，约束 $P^+(d)<p_i$、$p_i\ge103$ 且 $p_i d\le M_{p_i}$ 选出的下标构成单一区间 $[i_0(d),i_1(d))$。这里 $P^+(1)=1$。给定 $d=\prod_{j<i} p_j^{b_j}$，设

$$
H_{d,i}=\prod_{j<i} A_{p_j,b_j}\pmod{z^{24}}.
$$

区间内部每向前走一步，只需乘 $A_{p_i,0}$。于是可以按 $d\bmod W$ 分组，在每步先减去本步终止的 $H_{d,i}$，再加上新开始的项，随后计费，最后将合计多项式乘 $A_{p_i,0}$。若 $d$ 的素因子下标都小于 $j$，继续加入新素因子 $p_\ell$ 时要求 $\ell\ge j$，还须 $\ell+1<i_1(d)$。一旦 $p_\ell^a d$ 在新起点已超过上限，该素数更高幂均可跳过。由此枚举恰好一次每个可能的 $d$。

mid_pulse_base.cpp 仅在区间两个端点通过多项式除法计算 $H_{d,i}$。加项取下端点，减项取上端点。减后若为负则截到零，因为真实的剩余量非负。每步递推向下舍入，得到可扣的近端质量下端点。其余全部质量、遗漏质量和轮筛规则与先导算例相同。

## 不作分段增广的试除下测度

在 $qd>M_q$ 的一次幂部分进而对 $13\le p\le97$ 试除。这里不使用 Fourier 变换，所有试除模数使用同一组精确有理数权重。计费素数 $q$ 的所有秩限制仅施加到 $p<q$。把

$$
P_0(q)=\prod_{13\le p<q}(1-\gamma_p/p)
$$

提到每项外，余下的秩零系数恒为一。对于 $p<103$ 保留 $1\le e\le4$，对 $p\ge103$ 仅保留 $e=1$。用 $R=2^{32}$，令

$$
m_{p,e,j}=\left\lfloor R\frac{\gamma_p(p-1)}{(p-\gamma_p)p^e}
                 P(J_p=j\mid T_p=e)\right\rfloor .
$$

其余正秩权重取零。置

$$
A^*_{p,b}(z)=1_{b=0}+
 \sum_{e\ge\max(1,b)}\sum_j (m_{p,e,j}/R)z^j .
$$

只保留总次数 $k\le15$。每步以 $2^{-60}$ 格向下计算 $P_0(q)$，再将 $P_0(q)\gamma_q/q$ 向下取到 $R^{-1}$ 格。若 $h2^{-k}<16$，将所得质量在相邻两个整数上精确插值，再把两份各自下取到 $R^{-1}$ 格。否则把阈值上取到不小于它的最近格点。格点依次为整数 0 到 16、$2^j i\ (1\le j\le7,\ 8\le i<16)$、2048 和 65536，重复项只保留一次。对真实节省

$$
(y-t)_+-(z-t)_+=\min(y-z,(y-t)_+),\qquad 0\le z\le y,
$$

提高阈值只会减小它。这里 $y,z$ 分别是通过 $W$ 与通过 97 试除后的计数。故这套测度上算得的节省总量不超过真实节省。特别地，试除用的子测度不必是计算轮筛主项时已经向下舍入的那一份。

对每个模数 $m=W,Wp$ 或 $105ps$ 只存单位剩余类。若选出的 $d$ 与试除素数 $p$ 有公因子，$p\mid qdu+1$ 不可能成立。所有包含 $p$ 的被击中计数均为零，因而可舍去这样的角位置。对每个单位 $r$，记 $F_{k,r}$ 为全部 $d\equiv r\bmod m$ 的约数多项式 $\prod_{p<q} A^*_{p,v_p(d)}$ 在次数 $k$ 上的系数和，$S_{k,r}$ 为其中 $qd\le M_q$ 的部分。所有乘积均自 $p=13$ 起。前缀至 101 按选择的幂 $b$ 逐项乘 $A^*_{p,b}$ 并将角位置从 $r$ 移到 $rp^b$。自 $q=103$ 起，在计费前先按上一节规则更新 $S$ 的区间端点项。用 $F_{k,r}-S_{k,r}$ 乘上当前计费系数，归入角位置 $qr$。随后以 $c=m_{q,1,1}/R$ 做更新

$$
F_{k,r}'= F_{k,r}+c(F_{k-1,r}+F_{k-1,q^{-1}r}),\qquad
 S_{k,r}'=S_{k,r}+c S_{k-1,r}.
$$

这一步对 $S$ 只延续已有的选项，选择新因子 $q$ 所产生的每个 $d$ 会在下一步作为区间起点加入。因 $q\ge103$，上述逆元总存在。

### 整数误差

所有角位置用格距 $2^{-56}$ 的非负整数表示。区间端点的多项式先取 $2^{-60}$ 的上下端点，转到 $2^{-56}$ 格时依各自方向取整。以 $\Delta$ 表示所有区间端点系数的最大格宽。乘法下取整用恒等式

$$
\left\lfloor \frac{xy}{2^{32}}\right\rfloor
 =\left\lfloor\frac{x}{2^{32}}\right\rfloor y+
 \left\lfloor \frac{(x\bmod2^{32})y}{2^{32}}\right\rfloor,\qquad 0\le y<2^{32}.
$$

mid_errors.py 用整数重新传播总质量的上界。对每个 $p$ 乘
$1+\sum_{e,j}(e+1)m_{p,e,j}/R$，再乘相应 $q$ 的一次幂权重并求和。此界同时覆盖任意模数的单个单位坐标及各次数，保证两倍未计费质量与已计费质量的总和各自小于 $2^{64}$ 格。

用 $E_k,B_k$ 表示 $F,S$ 在任一角位置的误差格数上界。初始化 $E_k=0$。在前缀中，因每个保留的移位均为置换，$E_k$ 除保留自身外，对每个非零 $a=[z^j]A^*_{p,b}$ 且 $1\le j\le k$，增加 $\lceil aE_{k-j}\rceil+1$，右端总用更新前的值。
每个指定剩余类的可能 $d$ 数量最多为

$$
H_m=\left\lceil\frac{\lfloor \max_q M_q/103\rfloor}{m}\right\rceil .
$$

各 $d$ 至多一加一减，且 $S$ 在步进期间不发生角移位，所以可从一开始就把 $B_k$ 设成 $2\Delta H_m$ 或更大的数。这样把所有未来的端点误差都提前计入，因为后续的非负传递中各项恒有系数为一的自身项。每步计费后改取

$$
E'_k=E_k+\lceil 2cE_{k-1}\rceil+1,\quad
 B'_k=B_k+\lceil c B_{k-1}\rceil+1\quad (k\ge1).
$$

若用帽号表示整数近似，则两项都是下端点，故

$$
-E_k\le (\widehat F-\widehat S)_+-(F-S)\le B_k .
$$

确实，去掉正部即得左侧不等式，而 $(\widehat F-\widehat S)_+\le F-\widehat S$ 给出右侧不等式。对当前非零计费系数 $w$，可能的低估量至多是 $\lceil w E_k\rceil+1$，可能的高估量至多是 $\lceil w B_k\rceil$。两者在各计费格点分别累加。需要上界的矩使用前者作修正，需要下界的矩使用后者作修正。

在固定约数或一对约数上，基础轮的每个单位剩余类至多对应一个有效的试除角位置。因此三类模数分别乘 $480,480,48$ 得到绝对误差上界。各模数与格点的误差合并后，后续矩计算完全按 E273-near.md 第 4、6 节办理。二次矩用于 $X\le10^6$，线性下界可用至 $X\le10^7$。把整数角质量转成 binary64 的那一次相对误差也包括在后续正项运算的 $10^{-9}$ 相对余量中。

## 高次幂与其他独立的直接节省

mid_direct.cpp 对 $a\ge2$ 保留 $q^a d\le10^{11}$，在 $X\le10^6$ 上直接试除到 997，并在一部分通过试除的 $u$ 上检查 $2^{nu}\equiv1\pmod{nu+1}$。这里 $n=q^a d>1000$，所以试除不会排除素数。若 $n\le3\cdot10^8$，检查 $u\le10^5$，否则检查 $u\le50000$。两段均只在 $nu+1<2^{50}$ 时做幂测试。候选数未通过任一必要条件即可删去。每个 $n$ 的约数多项式及阈值插值质量取下端点，仅对 $W$ 粗筛与新筛的正部之差计费。两段的乘积数分别为 37196 和 2801637。

幂测试调用上级目录 screen273.hpp 中的 fastpow。写 $v=nu+1$、$B=2^{52}$，从奇数 $v$ 自身开始迭代 $b\gets b(2-vb)\bmod B$ 五次，因初始 $vb\equiv1\bmod8$ 且每步正确位数加倍，得到 $v^{-1}\bmod B$。$B/v$ 用 binary64 近似后向零截整，误差至多一个整数，用一次加减 $v$ 修正，得到 $r=B\bmod v$。对 $0\le x<2v$，取 $\ell=x^2 b\bmod B$。平方后的新值为

$$
x'=v+\frac{x^2-\ell v}{B}.
$$

分子整除 $B$，且 $x^2<4v^2<vB$，故 $0\le x'<2v$。高 52 位相减正给出所需的商。遇到指数的非零位后，再乘 2 并按 $2v$ 约减。初值 $r$ 代表 1，逐位递推后将结果按 $v$ 约减并与 $r$ 比较。批量计算用当批最大数的二进长度，较短指数前补零。

若另在一次幂上对 $n>M_q$ 使用直接筛选，前一层必须从 97 的试除结果起算。这样同一个 $n$ 上计入的节省严格分为 $W$ 到 97 和 97 到新筛两部分。设一组固定 $n$ 的筛前、筛后计数分别为 $y(x),z(x)$。当 $x\mid x'$ 时，$y-z$ 与 $y$ 均不减，所以 $\min(y-z,(y-t)_+)$ 也不减。对角向试除和每一份直接试除，都可把已经证得的节省下界逐个取所有 $x$ 的偶约数上的最大值。取最大值发生在乘 $16/(77x)$ 之前。

最终的 mid_cells.py 对 $X\le10^{10}$ 用 $W$ 轮筛基准，对 $10^{10}<X\le10^{17}$ 用 $D(X)$。用累计两次的前缀和计算所有 $(y-t)_+$ 的整数阈值加权和。在各格按上端点计入主项、按下端点扣除各项节省。将全部质量缺损乘 $77/32$，再加上保留质量乘

$$
\frac{77}{32}-
 \sum_{\substack{2\mid x,\ x\le10^{17}\\x\ {\rm 11\text{-}smooth}}}
 \frac{\lfloor 10^{17}\,16/(77x)\rfloor}{10^{17}}D(x)
$$

作为共同余项。各格若得到负数，最终截到零。

## 运行环境与复算

中段使用 GCC、Python 3.10 或更新版本和 NumPy，在小端 x86-64 上运行。标准角质量递推只需要 128 位整数，直接费马检验程序使用 AVX-512F、AVX-512DQ 和 AVX-512IFMA。编译时保留断言，不开 fast-math。mid.params 是 high32.params 在 $p\le5002$ 上的限制。需要上一层目录的 screen273.hpp，以及同目录下的 near_fft.hpp、near_bound.cpp、near_roots.py、near_prepare.py、near_price.py、near_cells.py 和 tail273.py。

~~~sh
python3 near_roots.py
python3 mid_data.py --params mid.params --out mid.dat
g++ -O3 -march=native -std=c++17 mid_pulse_base.cpp -o mid_pulse_base
g++ -O3 -march=native -std=c++17 mid_direct.cpp -o mid_direct
g++ -O3 -march=native -std=c++17 -DLATE_PULSE -ffp-contract=off -fno-fast-math near_bound.cpp -o mid_pulse
./mid_pulse_base mid.params 100000000000 mid11.bin
./mid_direct mid.params 2 103 5002 1000 300000000 1000000 100000 11 997 1 midpowers.txt
./mid_direct mid.params 2 103 5002 300000000 100000000000 1000000 50000 11 997 1 midpowersB.txt
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mpf11.meta ./mid_pulse mid mpf11 1000000 10000000 97 1
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11cells.txt midpowers.txt midpowersB.txt --pulse mpf11.meta
~~~

mid_pulse_base.cpp 和 mid_direct.cpp 均包含 mid_base.cpp。mid_cells.py 使用 mid_price.py 读取三张粗筛矩阵，并把 mid_errors.py 的绝对误差界交给 near_price.py。mid_data.py 生成公共网格。为使用同一组读取程序，mid_pulse 仍读取 near_roots.dat 和 mid.dat 的 Fourier 数据，但 LATE_PULSE 开关下的整数递推不使用这些数值。中段计算的二进浮点部分仅限于整数角质量转型和矩的正项计算，不需要对数或 Fourier 误差。

运行时对每个新增试除素数输出一次 .bin。单线程可以在例如 67 的结果处续算。在支持 AVX-512 的环境，下面的指令使用 mid_simd.hpp 实现相同的整数递推。

~~~sh
g++ -O3 -march=native -std=c++17 -DLATE_PULSE -DPULSE_SIMD -include immintrin.h -ffp-contract=off -fno-fast-math near_bound.cpp -o mid_fast
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mp11.meta ./mid_pulse mid mp11 1000000 10000000 67 1
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mpf11.meta ./mid_fast mid mpf11 1000000 10000000 97 1 105 mp11.bin
~~~

向量程序把角位置存为一对 16 个 64 位无符号整数，按目标坐标 $r$ 递增遍历，从 $q^{-1}r$ 读出计费前的 $F,S$。两条向量中左移一位给出次数减一的源项。每个乘积逐道按前述除 $2^{32}$ 的恒等式运算。左插值格点为零的若干项可先在整数上累加，再写入第零和第一格。未计费总质量的上端点小于 30，含一次幂权重的总质量小于 4，故以 $2^{-56}$ 计的每次整型横向和小于 $2^{63}$。改变遍历顺序在此不改变任何舍入。

### 在一部分 $qd>10^{11}$ 上再直接筛选

mid_coupon.cpp 取 $103\le q\le1009$ 且 $10^{11}<qd\le10^{12}$ 的一次幂。这些项仍属于远端，未在近端另行计费。筛前计数取通过 97 的偶约数，筛后再要求通过 443，且在 $qdu+1<2^{52}$ 时通过基数 2 的费马测试。对 $X\le19200$ 直接算出差额，这一范围共有 512 个偶的 11-光滑数。试除与费马测试得到子集关系。约数和变换把两套指示量存成低、高两个字节，因每个 $X$ 的偶约数数目小于 128，按 16 位整数相加不会向上一个计数进位。每个 $qd$ 的角权重仍按 mid_base.cpp 的下端点，不按试除子测度再缩减。由真实的 $W$ 到 97 的收益加上 97 到新筛的收益有望远镜恒等式，这里可以独立使用两套下界。

mid_coupon.cpp 的费马测试用 $B=2^{52}$，每次平方后先按 $v$ 约减，再视指数位乘二并再次按 $v$ 约减。此时 $0\le x<v<B$，故 $x^2/B<v$，平方的中间式仍在 $[0,2v)$ 内。这样允许 $v<B$。输入按 52 位补零，不足批次的末尾只作填充。每个权重乘候选数上界的总和用 128 位累加并检查能放入 64 位，因此按 $X$ 累积的任一节省量也不会溢出。

~~~sh
g++ -O3 -march=native -std=c++17 mid_coupon.cpp -o mid_coupon
./mid_coupon mid.params 103 1009 100000000000 1000000000000 443 19200 1 mc11x.txt
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11xcells.txt midpowers.txt midpowersB.txt mc11x.txt --pulse mpf11.meta
~~~

末尾参数 1 表示对所有候选逐项计算。抽样用的其他步长不会出现在结论中。

### 高次幂的附加筛选

另在 $a\ge2,\ 10^{11}<q^a d\le10^{12}$ 的全部高次幂上，从 $W$ 轮筛直接计算一次节省。mid_coupon_powers.cpp 包含 mid_coupon.cpp，使用与一次幂相同的 512 个 $u$、443 试除和 $2^{52}$ 的幂检验上限。这一段枚举了 12312498 个乘积。该节省按整除关系延拓到 $X\le10^{17}$。它的 $a,q,n$ 支撑与原各直接筛选互斥，合计时没有重复扣除。

~~~sh
g++ -O3 -std=c++17 -march=native mid_coupon_powers.cpp -o mid_coupon_powers
./mid_coupon_powers mid.params mc11p.txt
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11plaincells.txt midpowers.txt midpowersB.txt mc11x.txt mc11p.txt --pulse mpf11.meta
~~~

上述表格尚未使用 $q\ge1013,\ qd>10^{11}$ 或 $103\le q\le1009,\ qd>10^{12}$ 的任何额外试除。这些一次幂可继续按 97 到新筛的正部之差扣减。

## 整数二次矩下界与最终表

这里对 E273-near.md 第 4 节的两种节省下界增加一个独立的可选下界。仍写 $y,m$ 为通过 $1155,105$ 的偶约数计数，$S,S'$ 为按这两个轮计算的试除命中总次数，$B'$ 为按 105 计算的同一候选成对命中总次数。记 $R_*$ 为从 $y$ 中筛去的不同候选数，$L=(y-t)_+$。沿用 $A=S$ 当 $L>0$，$A=S'$ 当 $L=0$。对每个 $X=x$ 和每个 $\lfloor 8t/m\rfloor$ 组取固定的 $c=k/64,\ 1\le k\le64$ 与 $\lambda>0$，另在组内允许按 $L$ 和 $\lceil4m/D(x)\rceil$ 分别选取 $h\ge0$。这里 $h$ 是辅助参数，与前几节的阈值分子无关。

令 $H=2^{20}$，要求 $\lambda,h$ 均为 $1/H$ 的整数倍。定义

$$
U(h)=\frac1H\min_{j\in\mathbb N,\ j\ge1}
       \left\lfloor\frac{H(h+\lambda j^2)}{j}\right\rfloor,\qquad
 \alpha=\min\{c,U(h+L)-U(h)\}.
$$

因为 $U$ 不减，$\alpha\ge0$。对所有非负整数 $s$，有 $U(h)s\le h+\lambda s^2$。由此得到逐点不等式

$$
\boxed{\ \min(R_*,L)\ \ge\
 \alpha A+U(h)S'-h-\lambda(S')^2-a(c)B'\ }.
$$

确实，当 $L>0$ 时，右端不超过 $cS-a(c)B'\le R_*$。同时 $A\le S'$ 且 $\alpha+U(h)\le U(h+L)$，故右端也不超过 $L$，这个推导还适用于 $L=0$。

在每个原组内，仅需按新的分类补算 $E1,EA,ES'$。原组的 $E(S')^2,EB'$ 仍有效，因而不需要重新计算成对试除。mid_dual_hist.cpp 只使用模数 $W$ 和 $Wp$。各项误差积分至多为原组同类误差乘相关系数的最大值，因为每个角位置对每个约数至多映入一个细分组。具体地，若 $e,f$ 分别是原程序给 $E1$ 的上修正和给 $EA,ES'$ 的下修正，则额外减去

$$
e\max h+f(\max\alpha+\max U(h)).
$$

各正、负项转有理数以前仍向各自方向放宽 $10^{-9}$。

mid_dual_pick.cpp 用浮点数挑选 $c,\lambda,h$。这些近似最优化结果只提供候选参数，证明不需要假定它找到最优解，或依赖任何浮点目标值。mid_dual_price.py 重新按整数计算全部 $U$ 和 $\alpha$，因为 $h/j+\lambda j$ 在 $j=\sqrt{h/\lambda}$ 左侧递减、右侧递增，故取前后两个正整数即可。程序在新下界、原来的两种下界和零之间逐组取最大值。

~~~sh
g++ -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math mid_dual_hist.cpp -o mid_dual_hist
g++ -O3 -std=c++17 -march=native mid_dual_pick.cpp -o mid_dual_pick
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mpdu.meta ./mid_dual_hist mid.dat mdh11.bin 97
./mid_dual_pick mpf11.bin mdh11.bin mdp11.bin
python3 mid_cells.py mid11.bin mid.dat mpf11.bin mid11allcells.txt midpowers.txt midpowersB.txt mc11x.txt mc11p.txt --pulse mpf11.meta --dual mdh11.bin mdp11.bin
~~~

结果 mid11allcells.txt 的公共误差是 $5210559\cdot10^{-16}$。加上 96 个格值后，得到

$$
\boxed{\ 0.0083863215145868\ } .
$$

在这个数里，一次幂 $qd>10^{11}$ 的 97 试除节省用了条件二次矩下界，进一步的 $103\le q\le1009,\ qd\le10^{12}$ 直接筛选覆盖 327552375 个乘积。高次幂的直接筛选使用全部三段。一次幂 $qd\le10^{11}$ 与 $q\ge5003$ 的费用都没有计入。若再用其他直接检验改进未覆盖的一次幂部分，所扣的必须仍是从通过 97 试除到新筛的真实节省下界。
