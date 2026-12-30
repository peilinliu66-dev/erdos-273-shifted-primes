# Erdős 273 的 A、B、C 三段代理价格

本节接 [中段紧化](../E273-中段紧化.md) 与 [晚段掩码](E273-晚段掩码.md)。用于全池压缩的带符号项。三段分别占用 $103\le q<5003$、$n=qd$ 的以下范围。$L$ 为终止试除的低素数部分上限，$L'$ 为对存活项另作费马检验的上限。

|表|$n$ 范围|$L$|$L'$|
|:---|:---|---:|---:|
|A|$(300000000,2400000000]$|2000000|465000|
|B|$(2400000000,24000000000]$|760000|140000|
|C|$(24000000000,100000000000]$|235000|25000|

## 1. 收费函数

仍将物理活跃标签的费用先在高素数参考秩上积分，先替换为上界函数，再压缩全部低素数轴。对每个 $n$ 加入所有通过以下必要条件的标签 $nu$，只限偶的 11-光滑 $u$。

1. 若 $u>L$，只要求 $\gcd(nu+1,1155)=1$。
2. 若 $u\le L$，要求 $nu+1$ 不被任何不超过 997 的奇素数整除。若同时 $u\le L'$、$nu+1<2^{50}$，再要求 $2^{nu}\equiv1\bmod(nu+1)$。

这是 [upper273.cpp](../upper273.cpp) 所用的全池，与真实布局无关。因 $nu+1>997$，不会误删素数。各标签只有一个模数，A、B、C 和 [分块代理](E273-分块代理价格.md)、[中高段代理](E273-中高段代理价格.md) 两两使用不同模数。

固定一段，令 $F=2^{58}$，$S=10^{18}$。沿用 [中高段代理](E273-中高段代理价格.md) 第 1 节按 $T_{<q}$ 的 $w_{n,k}$，并照相同的公式定义本段。令 $a_n$ 及 $b_{n,k}$ 为 [upper273.cpp](../upper273.cpp) 的整数权分子，满足

$$
b_{n,k}\le Fw_{n,k},\quad
 b_n=\sum_k b_{n,k}\le F\sum_k w_{n,k}\le a_n .
$$

即 $a_n$ 是按素因子递增逐次上取整的全权，$b_{n,k}$ 为截断指数、截断总次数后按整数 $k$ 插值的质量下端点。具体地 $b_{n,k}$ 包括程序存储到 Bin::wheel 的所有项，即使 $k$ 已超过直接计算中 $x\le L$ 的最大约数数目。

记 $Y_n(B)$ 为活跃集 $B$ 中属于 $n$ 的标签数。取

$$
P(B)=\frac1F\sum_n\left[(a_n-b_n)Y_n(B)
              +\sum_k b_{n,k}(Y_n(B)-k)_+\right].
$$

这个函数非负、单调、超模，因为各项都是计数的非负线性项或正部。对每个 $n,k$，舍去的系数 $Fw_{n,k}-b_{n,k}$ 所对应的正部不超过 $Y_n(B)$，故 $P$ 逐点上界原正部和。可以先用它替换，再补进所有扩大的标签并压缩。

## 2. 对齐费用与原程序的关系

令 $y_n(x)$ 为扩大池中 $u\mid x$ 的标签数，$z_n(x)$ 为所有 $u\mid x$ 中通过 1155 轮的标签数。令 $D(x)$ 为所有偶约数数目。定义

$$
\begin{aligned}
 V(x)&=\sum_{n,k} b_{n,k}(y_n(x)-k)_+ ,\\
 H(x)&=\sum_{n,k} b_{n,k}(z_n(x)-k)_+ ,\\
 U(x)&=\sum_n b_ny_n(x),\\
 G(x)&=H(x)-V(x),\qquad E(x)=U(x)-V(x).
\end{aligned}
$$

这些都是整数。$G$ 与 $E$ 随整除关系不减。前者见 [相容性](E273-compatibility.md) 第 1 节，后者等于 $\sum b_{n,k}\min(k,y_n(x))$。记 $G^*(x),E^*(x)$ 为在 $v\mid x,\ 2\mid v,\ v\le L$ 上分别取最大值。

Bin::finish 中 yhat 和 F0 是 $U,H$，score 在 $x\le L$ 上是 $V$，原程序在 $x\le10^{12}$ 使用

$$
Z(x)=\min(H(x)-G^*(x),\,U(x)-E^*(x)).
$$

所以 $V(x)\le Z(x)\le U(x)$。设 $a=\sum_n a_n,\ b=\sum_n b_n$，则

$$
V(x)\le FP(B(x))\le Z(x)+(a-b)D(x).
$$

余下 $x>10^{12}$ 用 $aD(x)$ 控制。这正是原来 upper_masks.cpp 的上价，故仍适用。

## 3. 没有扣足的折扣

将 $a_n$ 按 $r=n\bmod1155$ 合并为 $A_r$。定义

$$
W(x)=\sum_{2\mid u\mid x}\sum_{r=0}^{1154} A_r\,1_{(ru+1,1155)=1}.
$$

对任意 $v\mid x,\ 2\mid v,\ v\le L$，

$$
0\le Z(x)-V(x)\le E(x)-E^*(x)\le E(x)-E(v)
 \le W(x)-W(v).
$$

最后一步利用折扣的增量不超过新增标签数乘 $b_n$，又 $b_n\le a_n$，所有扩大池标签均已通过 1155 轮。令

$$
g(x)=W(x)-\max_{v\mid x,\ 2\mid v,\ v\le L}W(v).
$$

于是 $Z(x)\le FP(B(x))+g(x)$。[phase_abc.cpp](phase_abc.cpp) 只需一次递归遍历三段，按与原程序相同顺序和取整方式生成全部 $a_n$，将其合计到三个表的 $A_r$。每段的总质量与各类质量均为 64 位无符号整数，逐项检查加法溢出。未达截断时的最大乘积 $n p\le 10^{11}\cdot5002$ 不超过范围。

## 4. 从整数表求每格下价

固定 $C,m$，在该格的 $x\le10^{12}$ 上令 $p_x=P(X=x,m)$。记 $d_0=\lceil F E[D(X)1_{C,m}]\rceil$、$d_1=\sum_x \lfloor Fp_x\rfloor D(x)$。原表的上端点分子为

$$
s=\left\lceil\frac SF
 \left\lceil \frac{\sum_x \lceil Fp_x\rceil Z(x)+a d_0-b d_1}{F}
 \right\rceil\right\rceil.
$$

对外侧两次上取整依次扣除 $1/S$ 和 $1/F$，再用 $Z(x)\le aD(x)$ 控制 $\lceil Fp_x\rceil-Fp_x$ 所造成的高估。由上一节，

$$
E[1_{C,m}P(B(X))]\ \ge\
 \frac{s-1}{S}-\frac1F
 -\frac{a d_0-b_*d_1
 +a\sum_{x:p_x>0}D(x)+\sum_x \lceil Fp_x\rceil g(x)}{F^2},
$$

其中任何 $b_*\le b$ 都可用。将结果截到非负并向下取整到 $10^{-18}$ 格。右侧只利用本段原整数表，未占用公共余项。

[phase_abc.py](phase_abc.py) 使用 upper_masks.cpp 所包含的 Bin::finish 打印的 mass 一项。它以 11 个有效十进制数位记录 $b/F$，因为本次 stride=1。这里 $b/F<1$，即使只用 binary64，整数转浮点误差也小于 $2^{-52}$，除以 $2^{58}$ 精确，打印误差小于 $10^{-10}$。把打印值作为精确十进制有理数，减 $10^{-9}$ 后乘 $F$ 向下取整为 $b_*$。亦可在同一原程序中直接输出 A.bin.amount，用整数下端点 $b_*$ 与它比较即可。余下的折扣和取整均用整数，唯独计算 1155 轮的单个 $u$ 质量和时用有符号 64 位整数向量乘积，已经检查 $a<2^{60}$。

## 5. 命令和结果

按 [晚段掩码](E273-晚段掩码.md) 第 5 节生成各段数据时，将标准错误一并保存在相应的 upperAMask.log 等文件。已有表时只需最后三行命令。

~~~sh
./upper_masks A >upperAMask.txt 2>upperAMask.log
./upper_masks B >upperBMask.txt 2>upperBMask.log
./upper_masks C >upperCMask.txt 2>upperCMask.log
g++ -O3 -std=c++17 -march=native phase_abc.cpp -o phase_abc
./phase_abc >phase_abc.txt
python3 phase_abc.py A B C
~~~

|段|计费乘积数|$a$|$b_*$|下端点表|下端点和|
|:---|---:|---:|---:|:---|---:|
|A|30093658|38347555083324390|38347554360237061|upperAMaskLower.txt|0.000418641536742514|
|B|174631272|28296303183120049|28296300500205067|upperBMaskLower.txt|0.000269066699924169|
|C|396951622|12018939257030071|12018933770271264|upperCMaskLower.txt|0.000101424620603227|
