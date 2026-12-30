# 273 试除次数的整数优化

沿用 E273-hybrid.md 第 1、4、10 节中的混合轮及一阶、二阶矩。这里给出一种额外的试除收益下界，不改变任何候选的实际筛选。新旧下界对每个大组取最大值。

## 1. 逐点约束

设 $d=D(x)$，$m$ 为通过 105 的候选数，$y$ 为通过 1155 的候选数，$t$ 为插值后的非负整数阈值，$L=(y-t)_+$。只在 $t<m$ 的位置计算。大组号为 $j=\lfloor8t/m\rfloor$。细分组号为 $L$ 和 $g=\lceil4m/d\rceil-1$，因此

$$
m\le M=\lfloor(g+1)d/4\rfloor.
$$

记 $Y$ 为混合轮的命中总次数，$B=\sum_u\binom{h_u}2$ 为同一候选的命中对总数，其中 $h_u$ 为该候选在混合轮中命中的次数。各候选至多命中 $K=31$ 次，因为试除素数只取 13 至 151 的子集。令 $R$ 为通过 1155 后被试除剔除的不同候选数，$A$ 在 $L>0$ 时为这些候选的命中总次数，在 $L=0$ 时取 $Y$。始终有 $A\le Y$。

每个大组固定非负整数 $a,\lambda$。每个细分组固定非负整数 $\alpha,u$，令 $v=\alpha+u$。统一用 $H=2^{24}$ 表示这些参数的分母。所求证书为

$$
H\min(R,L)\ \ge\ \alpha A+uY-h-\lambda Y^2-aB.
$$

下面的整数算法只需给出适当的 $h$。参数的选择和是否最优都不影响正确性。

## 2. 贪心求截距

给定 $r,c\ge0$，在 $r$ 个单价 $v$ 的位置、$c$ 个单价 $u$ 的位置各放置 $0,\dots,K$ 个单位。若各位置的数量为 $z_i$，单价为 $p_i$，则记

$$
G(r,c)=\max\left\{\sum_i\left(p_i z_i-a\binom{z_i}2\right)-\lambda\left(\sum_i z_i\right)^2\right\}.
$$

固定总量 $s$ 时，各位置的边际收益依次为 $p_i,p_i-a,\dots,p_i-(K-1)a$，按非增顺序合并，取最大的 $s$ 项。相等时按同一位置的先后顺序取即可。总量从 $s$ 增到 $s+1$ 的边际成本是 $\lambda(2s+1)$，所以当下一项不严格超过此值时即可停止。若同价 $z$ 的项有 $n$ 个且 $\lambda>0$，其中可取的个数为

$$
\min\{n,\lfloor(z+\lambda-1)/(2\lambda)\rfloor-s\}
$$

（已通过正收益测试）。这避免逐个单位枚举，全部使用整数。

若 $R\ge L$，因 $A\le Y$，可把全部候选放入 $M$ 个单价 $v$ 的位置，故只需 $h\ge G(M,0)-HL$。若 $R<L$，则 $L>0$，必有 $y=L+t$。混合轮中所有未通过 1155 的候选数至多为

$$
m-y\le m-L-\lceil jm/8\rceil\le M-L-\lceil jM/8\rceil.
$$

最后一步使用 $m-\lceil jm/8\rceil$ 随整数 $m$ 不减。令 $C=\max\{0,M-L-\lceil jM/8\rceil\}$。计入 $A$ 的候选占 $R$ 个位置，其余命中放入 $C$ 个位置。因此取

$$
h=\max\left(0,\ G(M,0)-HL,\ \max_{0\le r<L}(G(r,C)-Hr)\right)
$$

即可。空的位置按零处理。$\alpha A+uY$ 恰好把通过 1155 的命中按单价 $v$、其余按单价 $u$ 计费。允许多个空位或把候选数上限取大不会使上界减小。

## 3. 证书核算

cut_generate.py 使用 cut_lp.py 与 integral_lp.py 挑选候选系数。选择时的稀疏线性规划只调用浮点数，生成文件中只保存非负整数 $a,\lambda,\alpha,u$ 和下标。没有写入的细分组取 $\alpha=u=h=0$。没有写入的大组只使用原本下界。cut_bound.py 重新按第 2 节的算法求全部截距。随后用大组的 $EB,EY^2$ 上端点、各细分组的 $EA,EY$ 下端点与 $E1$ 上端点，合并第 1 节的不等式。误差仍按 E273-middle.md 中细分组误差的同一方向计算，即另扣

$$
(\max h)e+(\max u+\max\alpha)f
$$

后除以 $H$ 向下取整。这里 $e,f$ 分别为大组质量上修正及命中数下修正。对应程序为 cut_apply.py 和 near_price.py。数值优化需要 SciPy，整数核算无需优化器。

## 4. 用精确的粗筛计数范围缩小截距

由于 $n=qd$ 与 1155 互素，可对其 480 个单位剩余类穷举。对每个 $x$ 的每个偶约数先检查是否通过 105 和 1155，再作整除和变换，得到该剩余类相应的 $m,y$。对全部满足 $t<m$ 的格点归入 $(j,g,L)$。cut_geometry.py 逐组取 $m,y,m-y$ 的三个最大值 $M_*,Y_*,C_*$。

在 $R<L$ 情形，公式中的 $C$ 可缩小为 $C_*$。在 $R\ge L$ 且 $L>0$ 时，最多只有 $Y_*$ 个位置可用单价 $v$，其余位置使用单价 $u$。故可将 $G(M,0)$ 换为 $G(Y_*,M_*-Y_*)$。其有效性只需 $v\ge u$，因为对于达到实际的 $m,y$，可以先补足到 $M_*$ 个位置，然后把其中 $Y_*-y$ 个低价位置改用高价。若 $L=0$ 则按 $A=Y$ 的定义保留 $G(M_*,0)$。

## 5. 复算

先按 E273-hybrid.md 第 10 节产生所用矩表。下面的临时目录须与生成混合轮数组时一致。未用单独临时目录时可设为当前目录。线性规划只为前若干个偶光滑数选择参数，其余仍取原始下界。若替换为采用更多试除素数精细计数的混合轮，先前保存的线性规划系数仍可作为相同维度的候选，因为证明对每组非负整数参数都成立。

~~~sh
tmpdir="${JSP_TMP_OUT:-.}"
python3 cut_generate.py mh19 1985 "$tmpdir"/mh19cuts.txt
python3 cut_apply.py mh19 "$tmpdir"/mh19cuts.txt
python3 cut_generate.py hx29 1800 "$tmpdir"/hx29cuts.txt
python3 cut_apply.py hx29 "$tmpdir"/hx29cuts.txt
python3 high_discount.py hx29lpwidecells.txt hx29lpgpucells.txt hcgpu.txt hdgpu.txt
~~~

本次 mh19lpcells.txt 的总上界为 $0.0080648099758521$，hx29lpgpucells.txt 的总上界为 $0.0054033623044920$，均已包括公共误差。后者包括两次主机与两次设备端的直接筛选。前者包括 fc13A、fc13B、fc13C，不含 gpuA273、gpuB273 及 outer 的八项。相容性见 E273-compatibility.md。

混合轮的高段截止点继续推进到 31 时，仍使用 hx29 生成的系数作候选。保留前述临时目录设置。

~~~sh
./hybrid_bound high32.dat "$tmpdir"/hx31.bin 10000000 127 31 1
./hybrid_hist high32.dat "$tmpdir"/hx31H.bin 127 10000000 31
python3 hybrid_price.py 31 --probe
./mid_integral_pick "$tmpdir"/hx31proposal.bin "$tmpdir"/hx31H.bin "$tmpdir"/hx31I.bin
python3 cut_apply.py hx31 "$tmpdir"/hx29cuts.txt
python3 high_discount.py hx31lpwidecells.txt hx31lpgpucells.txt hcgpu.txt hdgpu.txt
~~~

这时高段增加的模数为 6 个单素数、150 个双素数，误差合计分别低于 $1.58\cdot10^{-9}$ 和 $6.64\cdot10^{-8}$。hx31lpgpucells.txt 包括公共余项的总上界为

$$
\boxed{0.0053788697894286}.
$$

这张表整体替换 hx29lpgpucells.txt。

中段在此前各次修正皆保留的情况下把截止点推进到 23。仍使用 mh19 生成的系数作候选。

~~~sh
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh23.meta ./hybrid_pulse mid.dat "$tmpdir"/mh23.bin 1000000 151 23 1
EXTRA_DATA=extra13.dat ./hybrid_extra mid.dat "$tmpdir"/me23.bin 1000000 151 23 1
MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh23H.meta ./hybrid_mid_hist mid.dat "$tmpdir"/mh23H0.bin 97 23
EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat "$tmpdir"/mh23H.bin 151 "$tmpdir"/mh23H0.bin
python3 hybrid_mid.py 23 --probe
./mid_integral_pick "$tmpdir"/mh23proposal.bin "$tmpdir"/mh23H.bin "$tmpdir"/mh23I.bin
python3 cut_apply.py mh23 "$tmpdir"/mh19cuts.txt
~~~

中段新增单、双模数为 4 个和 76 个，第一部分低估余量合计分别低于 $9.47\cdot10^{-10},1.80\cdot10^{-8}$，高估余量合计分别低于 $6.22\cdot10^{-8},3.66\cdot10^{-8}$。第二部分 44 个双模数的绝对余量合计低于 $4.25\cdot10^{-11}$。mh23lpcells.txt 的总上界含公共余项为

$$
\boxed{0.0080283128430350}.
$$

这张表替换 mh19lpcells.txt。其余扣减的适用范围未变。
