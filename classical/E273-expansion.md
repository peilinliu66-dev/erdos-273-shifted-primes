# Erdős 273 大低秩、长区间与增广费用

沿用 E273-cuts.md 和 E273-occupancy.md 的估价。以下各量均在原来的 96 格上计算，公共余项不动。中段之外的直接核算仍按 E273-compatibility.md 衔接。

## 1. 把固定轮扩展到全部显式低秩

在 $10^{10}<x\le10^{17}$ 上原有基准直接按 $D(x)$ 收费。可以在这一区间照常使用

$$
y_r(x)=\#\{u:2\mid u\mid x,\ \gcd(ru+1,1155)=1\}.
$$

第一次先以 $x\bmod 1155$ 计算，以后沿素因子方向累加。这里 $x$ 为偶的 11-光滑数。最大 $D(x)$ 为 11520。仅对已明确分配的角质量 $w_{r,t}$，从原来的基准扣去

$$
\sum_{r,t}\frac{\lfloor Rw_{r,t}\rfloor}{R}
 \left((D(x)-t)_+-(y_r(x)-t)_+\right)
$$

乘 $16/(77x)$ 后的下端点。高段两个区间都取 $R=10^{13}$，质量来自 high32.full 及 high32far.full，最后一个虚阈值置零。中段取 $R=10^{14}$，质量来自 mid11.bin 里非负截断后的第一次幂部分及高次幂部分。后者是用于构造上界的角质量表，不必视为真实质量的下界。因为是在同一个放大的质量表上把 $D(x)$ 换成 $y_r(x)$，所减的非负量不超过这次替换使上界下降的数值。高段原本先合计质量后上取整的地方，也满足合计质量的上端点不小于所有单独下端点之和。

角质量数值先用整数前缀和转成每个整数候选数的费用值。若 $A$ 为全部质量各自向上取整后的总格数，程序执行前检查 $A(1+\max D)<2^{63}$。最终按 $10^{-25}$ 格下取整乘入低秩概率，按 $10^{-16}$ 格下取整后扣除。

~~~sh
python3 lowx_extend.py price mid wideXmid.txt
python3 lowx_extend.py price high wideXhigh.txt
~~~

中段、$5003\le q\le400000$、$400000<q\le4000000$ 三处改善分别超过 $0.0000017073759643$、$0.0000267383725695$、$0.0000020222651633$。同样的 wideXmid.txt 或 wideXhigh.txt 只能计入一次。

## 2. 扩大条件二次矩的低秩范围

原本在大低秩区域只用线性下界。在同一个试除子测度、同一个阈值下增加一项用较少试除素数核算的条件二次矩下界，按 $x$ 与原下界取最大。中段只用 $\mu$ 上 97 以内的试除素数，因此仍不超过已有的 97 或 151 试除收益。高段仍用每个分段至多一个正秩的子测度，只试除到不超过 127 的素数。因此两处均未涉及 E273-occupancy.md 的额外测度。

原程序先对各组选择参数和下界，然后把 $16/(77x)$ 乘入，按 $Q=10^{25}$ 格下取整，记结果为 $g(x)$。令

$$
A(X)=\max_{x\mid X}xg(x),\qquad
 A'(X)=\max\left(A(X),\max_{x\mid X}xg_{\rm new}(x)\right).
$$

两个最大值只考虑各自算过的 $x$。不论旧表中同一 $X$ 处还合计了多少其他直接核算 $b\ge0$，用上新下界后，至少可多扣

$$
\lfloor(A'(X)+b)/X\rfloor-\lfloor(A(X)+b)/X\rfloor
 \ \ge\ \lfloor(A'(X)-A(X))/X\rfloor.
$$

这是 expanded_tables.py 按格另行扣除的量。形成表中各格时可能出现的非负截断不影响此结论，因为 $((c-d)_+-e)_+=(c-d-e)_+$ 对 $e\ge0$ 成立。

扩大范围后，高段的二次矩截止点为 $10^8$，中段为 $3\cdot10^7$，两者的线性下界都以 $10^9$ 为上限。原程序同一求和路径上的有序对数可改用 $864^2<750000$，其他操作不变。每次基本正量加法或乘除造成的相对误差至多为 $2^{-52}$，故 $10^{-9}$ 仍足够。模数少于早先试除轮，角格及格点误差照原算法重新计算。中段试除素数 $p\le61<103$，故所有收费素数仍在相应乘法群中可逆。

## 3. 当前组右端增广产生的额外费用

这一节只对 $5003\le q\le400000$ 的一次幂另作扣减。用 $T^-=T_{<q}$ 表示真实前缀，$T^+=T_{\le r}$ 为按所在组右端 $r$ 增广的前缀。各前缀共享全部已有素数的秩和随机二进次数。令 $Y_n=Y_{127}(n,x)$，$h=\delta_q(q-1)$。先前的高段基准在所有轮筛收益扣除之后，仍上界

$$
\mathcal C^+(q)=
 E\left[\frac{\gamma_q}q\sum_{d\mid T^+}f_{h2^{-J^+}}(Y_{qd})\right].
$$

这里不再作阈值格点插值，因为插值后的同一试除规则的正部费用更大。对真实前缀真正需要的是相同式子的 $\mathcal C^-(q)$。后续由 127 到 997 和费马检验的四段直接收益直接从 $\mathcal C^-(q)$ 上扣。因而还可另扣 $\mathcal C^+(q)-\mathcal C^-(q)$ 的下界。此量逐点非负，因 $T^-\mid T^+$ 且 $J^-\le J^+$。

只取此前各组至多一个正秩且它等于 1、当前组恰好一个正秩且它等于 1 的事件。还要求当前组的非零秩所对应的素数 $p$ 满足 $p\ge q$。此时 $T^+=pT^-$，$J^+=J^-+1$。对每个 $d\mid T^-$，记 $t=h2^{-(J^-+1)}$，两次费用的差分成两笔

$$
f_t(Y_{qd})-f_{2t}(Y_{qd})=\min\{t,(Y_{qd}-t)_+\},\qquad
 f_t(Y_{qpd}).
$$

二者各自随 $x$ 的整除关系不减。

令 $[\ell,b]$ 是包含该组收费 $t$ 的区间。格点为 0 和 $i2^a/32$，其中 $8\le i\le15$，$a\ge0$，在超过所需最大值后截断。因这一分组正是原本按 $h$ 的二进前三个小数位所分组，固定 $J^-$ 后同组 $t$ 位于相邻格点间，程序仍用整数检查。令 $y=Y_W(n,x)$，$S$ 表示通过 $W$ 后从 13 至 127 的全部试除命中次数。则 $Y_n\ge y-S$。当 $y>b$ 时，令 $\rho=\min(1,\ell/(y-b))$。逐点有

$$
f_t(Y_n)\ge(y-b)-S,\qquad
 \min\{t,(Y_n-t)_+\}\ge \rho(y-b)-\rho S .
$$

第二式因为右侧既不超过 $\rho(y-b)\le\ell\le t$，也不超过 $(Y_n-t)_+$。在 $y\le b$ 时使用零。每个 $x$ 按 $\lfloor32 b/y\rfloor$ 将余下各项分成 32 组，每组分别合计正项与负项，计算差的正部，再全部相加。

仍取 E273-near.md 的 $w_p=\alpha_p+\beta_p$，其既可以作收费质量 $\gamma_p/p$ 的下界，也可以作秩等于一相对零秩的概率比下界。设 $\chi$ 为乘法特征，$Z=\sum_{p\in I}w_p\chi(p)$，$c=\sum_{p\in I}w_p$。设 $V_k(\chi)$ 是当前组 $I$ 处理前的系数。对两笔费用，直接使用角因子

$$
A=\sum_{q\in I} w_q\chi(q)\sum_{\substack{p\in I\\p\ge q}}w_p,\qquad
 B=\tfrac12\left(Z^2+\sum_{p\in I}w_p^2\chi(p^2)\right).
$$

后式由 $p,q$ 的对称性得到，确实包含 $p=q$。分别乘以 $V_k(\chi)P_0(r)$ 后，按上面的 $[\ell,b]$ 归组。随后才按 $V'_k=V_k+(Z+c)V_{k-1}$ 处理下一收费组。原前缀、$P_0$、权重格点以及所有模数的非单位约定均沿用 E273-near.md。

新代码为 artificial.cpp 和 artificial_price.py。正向变换采用模 $W$ 和模 $Ws$，其中 $13\le s\le127$ 为试除素数。计算 $A$ 时内层尾和先在 $10^{-24}$ 格上精确计算。记组内素数个数为 $m$，程序检查 $m\le3000$。对 $P_0(r)A,P_0(r)B$ 的模长使用 $P_0(r)c^2$。浮点误差可取

$$
24(f+m+100)\,2^{-52} P_0(r)c^2
$$

的向上端点，其中 $f$ 为前向变换常数。确实，每个角位置计算 $A$ 与 $B$ 对角项时至多累加 $m$ 次，权重转换、乘法与变换后误差分别低于 $(f+m+40)2^{-52}$ 乘系数和。$Z$ 的平方再乘至多三倍这种相对系数和的上界，复数加法与最终乘法由前面的常数覆盖。按原方法递推 $V_k$，与 $P_0(r)A,P_0(r)B$ 相乘并逆变换。若 $\eta_i$ 是第 $i$ 个区间的二范数误差，对于每个偶约数和试除素数，每个基础轮单位类只对应一个试除角位置，故所有分组的误差绝对值和至多为 $22\eta_i$ 乘 $D(x)$。两笔费用再乘 2。因为每个位置的加权因子属于 $[0,1]$ 或不超过 $D(x)$，且各位置只落入一个组，这一界无需再乘 32。计算时取各组差的正部后一次性减去该总误差，使用正部函数的 1-Lipschitz 性即可。最后沿整除关系向上延拓，再乘 $16/(77X)$ 的质量。

对上述分组和角格求和，最长路径不超过 $480\cdot120\cdot26+864+100<1.6\cdot10^6$ 次正项累加。因此在 binary64 结果上附加双向 $10^{-9}$ 余量同样足够。

## 4. 合成命令

先在 E273-cuts.md 第 5 节的基础上把高段混合轮的截止点从 31 改为 37，继续沿用 hx29 的候选系数。其余预处理相同。临时目录用环境变量 JSP_TMP_OUT 指定，在生成混合轮数组后仍需维持相同设置。高段此次增加的七个单素数模数及 175 个双素数模数的误差合计分别低于 $1.86\cdot10^{-9},7.79\cdot10^{-8}$。

~~~sh
./hybrid_bound high32.dat "$tmpdir"/hx37.bin 10000000 127 37 1
./hybrid_hist high32.dat "$tmpdir"/hx37H.bin 127 10000000 37
python3 hybrid_price.py 37 --probe
./mid_integral_pick "$tmpdir"/hx37proposal.bin "$tmpdir"/hx37H.bin "$tmpdir"/hx37I.bin
python3 cut_apply.py hx37 "$tmpdir"/hx29cuts.txt
python3 high_discount.py hx37lpwidecells.txt hx37lpgpucells.txt hcgpu.txt hdgpu.txt
python3 high_residual_price.py hx37lpgpucells.txt hx37r61cells.txt "$tmpdir"/hr61.bin
~~~

增广费用扣减之前的扩大范围复算如下。命令中的 mid_fast 和 near_bound 分别在 E273-middle.md 及 E273-near.md 中编译。

~~~sh
python3 expanded_tables.py save mh23 mh19
MID_PARAMS=mid.params MID_R=100000000000 MID_META=exm61.meta ./mid_fast mid "$tmpdir"/exm61 30000000 1000000000 61 1 105
python3 lowx_extend.py apply mh23r43cells.txt mh23r43wcells.txt wideXmid.txt
python3 expanded_tables.py apply mh23r43wcells.txt mh23r43xexm61cells.txt mh23orig.txt exm61

python3 expanded_tables.py save hx37 hx29
./near_bound high32 "$tmpdir"/exh73 100000000 1000000000 73 1 105
python3 lowx_extend.py apply hx37r61cells.txt hx37r61wcells.txt wideXhigh.txt
python3 expanded_tables.py apply hx37r61wcells.txt hx37r61xexh73cells.txt hx37orig.txt exh73
~~~

扩大低秩范围后，中段、高段分别降低至少 $0.0000361029633206,0.0000882226933578$。前者额外的 13 个单素数、78 个双素数模数误差中，低估余量合计分别小于 $3.08\cdot10^{-9},1.85\cdot10^{-9}$，高估余量合计分别小于 $1.21\cdot10^{-7},2.92\cdot10^{-8}$。后者的 16 个单素数、120 个双素数模数误差合计分别小于 $4.87\cdot10^{-9},1.36\cdot10^{-8}$。

~~~sh
g++ -O3 -std=c++17 -march=native -ffp-contract=off -fno-fast-math artificial.cpp -o artificial
./artificial 10000000 "$tmpdir"/artificial.bin
python3 artificial_price.py hx37r61xexh73cells.txt hx37r61xexh73acells.txt "$tmpdir"/artificial.bin
~~~

增广费用扣减计算中有 3781 个偶的 11-光滑数，$D$ 最大为 360，径向分组数为 92。基础轮及 26 个单素数模数的误差合计分别低于 $3.35\cdot10^{-13}$、$1.32\cdot10^{-11}$。延拓后该项扣减超过 $0.0000385902524220$。最终上界均已包含各自的公共误差。

|适用表|总上界|公共误差|
|---|---:|---:|
|mh23r43xexm61cells.txt|$0.0077765839746133$|$0.0000000005210559$|
|hx37r61xexh73acells.txt|$0.0049881956380950$|$0.0000371682157091$|

中段仍含 fc13A、fc13B、fc13C，尚未计入 gpuA273、gpuB273 或 outer 的八个区域。高段已含 hcw9、hcw4b、hcgpu、hdgpu。两表均保留对早段和中段参数的原要求，适用边界见 E273-compatibility.md。
