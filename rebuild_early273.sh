#!/usr/bin/env bash
# Rebuild the 13 <= q <= 101 tables in an isolated output tree.
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset STARTQ PYTHONOPTIMIZE
usage() {
    cat <<'EOF'
Usage: bash rebuild_early273.sh NEW_DIRECTORY STAGE [STAGE ...]
  check           inspect the 96/384 tables and optional sizeB*.lin inputs
  core            regenerate five early arithmetic text tables (large)
  prices          derive eight upper/lower pairs and two .fee files
  parity          regenerate credit273, slope273, bridge273 .tbl files
  flows           build five legacy flow outputs from rank*.in
  matrices        convert five flow outputs into nine legacy .integer files
  fixed-bank      generate groupA*.rack with the fixed transition
  shift-bank      generate groupQ*.rack with the adaptive transition
  fixed-pack      compact groupA to grid12/grid96
  shift-pack      compact groupQ to shiftS/shiftM/shiftG
  pack384         optional groupA to foldD_ (384000 columns)
  linear          enumerate deleted large divisors for sizeB*.lin
  fixed-extra     build extB*.aux for plus/fast and related fixed versions
  shift-extra     build extQ*.aux for qshift
  tools           compile six replay programs (including AVX-512 versions)
  all             core prices parity flows matrices fixed-bank fixed-pack
                  shift-bank shift-pack linear fixed-extra shift-extra tools
  E273_TABLES     upstream text root (defaults to the source directory)
  E273_INPUT      optional directory of .out, .rack or .lin intermediates
  E273_REFERENCE  compare generated .fee/.tbl/.integer/.lower/.lin/.tiny/.aux
                  records with the corresponding files under this directory
All output stays in NEW_DIRECTORY. Run producers before consumers.
EOF
}
if [[ $# -eq 0 || $1 == --help || $1 == -h ]]; then usage; exit 0; fi
if (( $# < 2 )); then usage >&2; exit 2; fi
fail() { printf 'error: %s\n' "$*" >&2; exit 1; }
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
tables=$(cd -- "${E273_TABLES:-$root}" && pwd -P)
input=
reference=
if [[ -n ${E273_INPUT:-} ]]; then input=$(cd -- "$E273_INPUT" && pwd -P); fi
if [[ -n ${E273_REFERENCE:-} ]]; then reference=$(cd -- "$E273_REFERENCE" && pwd -P); fi
cxx=${CXX:-g++}
py=${PYTHON:-python3}
out=$1
shift
plan=()
for part in "$@"; do
    case $part in
        all) plan+=(core prices parity flows matrices fixed-bank fixed-pack shift-bank shift-pack
                    linear fixed-extra shift-extra tools) ;;
        check|core|prices|parity|flows|matrices|fixed-bank|shift-bank|fixed-pack|shift-pack|pack384|linear|fixed-extra|shift-extra|tools)
            plan+=("$part") ;;
        *) fail "unknown stage: $part" ;;
    esac
done
declare -A seen=()
for part in "${plan[@]}"; do
    [[ ! -v seen[$part] ]] || fail "duplicate stage: $part"
    seen[$part]=1
done
mkdir -- "$out" || fail 'choose a new directory with an existing parent'
out=$(cd -- "$out" && pwd -P)
bin=$out/bin
dst=$out/graphs
mkdir -- "$bin" "$dst" "$out/additive"
printf 'Destination: %s\n' "$out"
cd -- "$root"
primes=(13 17 19 23 29 31 37 41 43 47 53 59 61 67 71 73 79 83 89 97 101)
cpp=(-O3 -std=c++17 -march=native)
vector=(-mprefer-vector-width=512)
compile() {
    local target=$1
    shift
    printf 'Compiling %s\n' "$target"
    "$cxx" "${cpp[@]}" "$@" -o "$target"
}
series() {
    local stem=$1 ext=$2 q
    for q in "${primes[@]}"; do
        [[ -s "$stem$q.$ext" ]] || fail "missing or empty file $stem$q.$ext"
    done
}
rack_prefix() {
    local name=$1
    if [[ -s "$dst/${name}13.rack" ]]; then
        rack="$dst/$name"
    elif [[ -n $input ]]; then
        rack="$input/$name"
    else
        fail "generate $name or set E273_INPUT"
    fi
    series "$rack" rack
}
check_text() {
    [[ -n $reference ]] || return 0
    "$py" -I - "$reference" "$@" <<'PY'
from itertools import zip_longest
from pathlib import Path
import sys
ref=Path(sys.argv[1])
for name in sys.argv[2:]:
    x=Path(name)
    with x.open(encoding='ascii') as a, (ref/x.name).open(encoding='ascii') as b:
        for i,(p,q) in enumerate(zip_longest(a,b),1):
            if p is None or q is None or list(map(int,p.split()))!=list(map(int,q.split())):
                raise ValueError(f'{x.name} differs at integer record {i}')
    print(f'Matched {x.name}')
PY
}
check_binary() {
    [[ -n $reference ]] || return 0
    "$py" -I - "$reference" "$@" <<'PY'
from itertools import zip_longest
from pathlib import Path
from struct import Struct
import sys

ref=Path(sys.argv[1])
def records(x):
    with x.open('rb',buffering=1048576) as f:
        def read(fmt):
            s=Struct('<'+fmt)
            return s.unpack(f.read(s.size))
        if x.suffix=='.aux':
            row=Struct('<161Q')
            while (buf:=f.read(row.size)):
                yield row.unpack(buf)
            return
        head=read('ii8Qi640QQ')
        q,K,n=head[0],head[1],head[-1]
        if not x.stem.endswith(str(q)) or K!=512:
            raise ValueError(f'{x} has an invalid header')
        yield head
        for _ in range(n):
            ticket=read('ii8Q')
            t,k=ticket[:2]
            if not (0<t<=sum(y.bit_count() for y in ticket[2:]) and 0<k<=160):
                raise ValueError(f'{x} has an invalid ticket')
            yield ticket
            yield read('iQ'*k)
        for _ in range(K):
            yield read('160Q')
        if f.read(1):
            raise ValueError(f'{x} has a trailing byte')
for name in sys.argv[2:]:
    x=Path(name)
    for i,(a,b) in enumerate(zip_longest(records(x),records(ref/x.name)),1):
        if a!=b:
            raise ValueError(f'{x.name} differs at integer record {i}')
print('Matched',len(sys.argv)-2,'binary files by integer record.')
PY
}
core_tables() {
    compile "$bin/early" additive/early_bound.cpp
    compile "$bin/earlymask" earlymask273.cpp
    compile "$bin/adapt" adapt273.cpp
    compile "$bin/adlower" adaptlower273.cpp
    "$bin/early" 100000000000 1 1 > "$out/additive/early_100.txt"
    "$bin/earlymask" 100000000000 1 1 > "$out/earlymask273.txt"
    "$bin/adapt" 100000000000 "$out/admask273.txt" > "$out/ad11b.txt"
    "$bin/adlower" 100000000000 > "$out/adlower273.txt"
    text_stage core
}
parity_tables() {
    local p
    for p in credit slope bridge; do
        compile "$bin/${p}273" "${p}273.cpp"
        "$bin/${p}273" 2000000000 64 > "$dst/${p}273.tbl"
        check_text "$dst/${p}273.tbl"
    done
}
flow_tables() {
    local r
    compile "$bin/qhubexact" graphs/qhubexact.cpp
    compile "$bin/qmask" graphs/qmask.cpp
    compile "$bin/amatch" amatch273.cpp
    "$bin/qhubexact" 1500000 25 128 5000 < graphs/rankp14.in > "$dst/qhubp14.out"
    for r in 14 22; do
        "$bin/qmask" 1500000 25 128 5000 < "graphs/rankm$r.in" > "$dst/qmaskm$r.out"
        "$bin/amatch" 1500000 25 16 5000 < "graphs/rankm$r.in" > "$dst/qmaskam$r.out"
    done
}
bank_tables() {
    local kind=$1 prefix=groupA
    local opts=(-DMAKE_BANK)
    if [[ $kind == shift ]]; then prefix=groupQ; opts+=(-DSHIFTQ_LAW); fi
    compile "$bin/$kind-bank" "${opts[@]}" ledger273.cpp
    "$bin/$kind-bank" 1300000000 512 0 25 "$dst/$prefix"
    series "$dst/$prefix" rack
}
fixed_pack() {
    rack_prefix groupA
    compile "$bin/flatpack" flatbank273.cpp
    "$bin/flatpack" compact "$rack" "$dst/grid12" 12000
    "$bin/flatpack" compact "$rack" "$dst/grid96" 96000
    series "$dst/grid12" tiny
    series "$dst/grid96" tiny
    check_binary "$dst/"grid{12,96}*.tiny
}
fold_pack() {
    if [[ ! -x $bin/foldpack ]]; then
        compile "$bin/foldpack" "${vector[@]}" foldbank273.cpp
    fi
    if [[ $1 == 384 ]]; then
        rack_prefix groupA
        "$bin/foldpack" "$rack" "$dst/foldD_" 384000 0 0
        series "$dst/foldD_" tiny
        check_binary "$dst/"foldD_*.tiny
    else
        rack_prefix groupQ
        "$bin/foldpack" "$rack" "$dst/shiftS" 12000 0 0
        "$bin/foldpack" "$rack" "$dst/shiftM" 36000 0 0
        "$bin/foldpack" "$rack" "$dst/shiftG" 96000 0 0
        series "$dst/shiftS" tiny
        series "$dst/shiftM" tiny
        series "$dst/shiftG" tiny
        check_binary "$dst/"shift{S,M,G}*.tiny
    fi
}
extra_tables() {
    local kind=$1 prefix=extB
    local opts=()
    if [[ $kind == shift ]]; then prefix=extQ; opts+=(-DSHIFTQ_LAW); fi
    compile "$bin/$kind-extra" "${opts[@]}" extra273.cpp
    "$bin/$kind-extra" 100000000000 "$dst/$prefix" 1600000
    series "$dst/$prefix" aux
    check_binary "$dst/$prefix"*.aux
}
require_vector() {
    grep -qw avx512f /proc/cpuinfo || fail 'AVX-512F is required by the original vector translation unit'
}
tools_stage() {
    require_vector
    compile "$dst/flat273" "${vector[@]}" flatbank273.cpp
    compile "$dst/static273" "${vector[@]}" staticbank273.cpp
    compile "$dst/band273" "${vector[@]}" band273.cpp
    compile "$dst/plus273" "${vector[@]}" -DEXTRA_BAND band273.cpp
    compile "$dst/fused273" "${vector[@]}" fused273.cpp
    compile "$dst/qshift273" "${vector[@]}" -DSHIFTQ_TABLE fused273.cpp
}

# Re-evaluate the rational text interfaces independently of optimizer imports.
text_stage() {
    "$py" -I - "$1" "$root" "$tables" "$out" "$input" <<'PY'
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import ceil, floor
from collections import defaultdict
import sys

stage=sys.argv[1]
root,src,out=map(Path,sys.argv[2:5])
prior=Path(sys.argv[5]) if sys.argv[5] else None
dst=out/'graphs'
S=10**18
FS=10**15
PS=10**22
WS=10**10
N=55440
Q=(13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101)
th=(326,300,267,339,328,301,327,313,339,329,324,319,335,345,352,342,348,352,348,363,371)
E=list(product(range(1,5),range(3),range(2),range(2),range(2)))
mu=[F((4,2,1,1)[a-1]*(6,2,1)[b]*(4,1)[c]*(6,1)[d]*(10,1)[e],N) for a,b,c,d,e in E]
def check(x,why):
    if not x:
        raise ValueError(why)
def rows(file):
    with file.open(encoding='ascii') as f:
        for line in f:
            if line.strip():
                yield list(map(int,line.split()))
def upstream(file):
    return out/file if (out/file).is_file() else src/file
def external(file):
    if (dst/file).is_file():
        return dst/file
    if prior is None:
        raise ValueError(f'generate {file} first or set E273_INPUT')
    return prior/file
def raw(file,n,base=False):
    head,*data=rows(file)
    check(len(head)==5 and head[0]>0 and head[4]>=0,file)
    check(len(data)==n and all(len(t)==7 and tuple(t[:5])==E[i%96] and t[5]>=t[6]>=0
                               for i,t in enumerate(data)),file)
    if base:
        check(head==[S,10**11,26,101,0] and all(v[-1]==0 for v in data),file)
    return [F(t[5]-t[6],head[0]) for t in data],F(head[4],head[0])
def load(file,n):
    return raw(upstream(file+'.txt'),n)
def column(name):
    return raw(upstream(name+'.txt'),384,True)[0]
def add(a,b):
    check(len(a)==len(b),'length')
    return [x+y for x,y in zip(a,b)]
def cell160():
    for a,b,h in product(range(1,6),range(4),range(8)):
        i=(min(a,4)-1)*24+8*min(b,2)+h
        masks=[j for j in range(4) if j&((a>=4)+2*(b>=2))==(a==5)+2*(b==3)]
        mass=mu[i]*F(sum((2,2,1,1)[j] for j in masks),6)
        yield (a,b,h),[96*j+i for j in masks],mass
cells=list(cell160())
check(sum(mu)==sum(v for _,_,v in cells)==F(1,2),'even mass')
upper,disc,lower=map(column,('earlymask273','admask273','adlower273'))
adaptive=[x-y for x,y in zip(upper,disc)]
check(all(0<=a<=b for a,b in zip(lower,adaptive)),'adaptive masked prices')
def amount(v):
    return [sum(v[j] for j in ids)/p for _,ids,p in cells]
def check_base():
    e=raw(upstream('additive/early_100.txt'),96,True)[0]
    d=raw(upstream('ad11b.txt'),96,True)[0]
    for name,a,want in [('early96',e,82979259862351449),('discount96',d,486573582659421),
                        ('early384',upper,82979259862357443),('discount384',disc,486573582655538),
                        ('adaptive384',adaptive,82492686279701905),('lower384',lower,80718093631334841)]:
        check(S*sum(a)==want,name)
        print(name,want,'/',S)
    if stage=='core':
        for name,n in [('additive/early_100',96),('earlymask273',384),('admask273',384),
                       ('ad11b',96),('adlower273',384)]:
            file=Path(name+'.txt')
            if (src/file).is_file():
                check(raw(src/file,n,True)==raw(out/file,n,True),f'different rebuilt entries: {name}')
                print('Matched source integer entries:',name)
def check_linear():
    A=[0]*160
    for q,t in zip(Q,th):
        table=list(rows(external(f'sizeB{q}.lin')))
        check(len(table)==160 and all(len(r)==3 and 0<=r[2]<=r[1] for r in table),q)
        for i,((a,b,h),_,_) in enumerate(cells):
            A[i]+=sum(z*1000//((1000-t)*q) for ((r,s,u),_,_),(_,_,z) in zip(cells,table)
                      if r<=a and s<=b and h&u==u)
    total=sum(p*r/S for (_,_,p),r in zip(cells,A))
    gap=min(x-y-F(z,S) for x,y,z in zip(amount(adaptive),amount(lower),A))
    check(total==F(5017890939095861599,83160000000000000000000) and gap>0,'linear removal')
    print('sizeB total',total,'minimum remaining interval',gap)
def pool(name,money,lo,err,rest):
    check(len(money)==len(lo)==384 and len(rest)==96 and err>=0,name)
    check(all(0<=x<=y for x,y in zip(lo,money)),name)
    with (dst/(name+'pure.integer')).open('x',encoding='ascii') as f:
        print(4,0,0,file=f)
        print(*(ceil(err*FS/m) for m in mu),file=f)
        print(*(ceil(x*FS/m) for x,m in zip(rest,mu)),file=f)
        print(*(ceil(x*FS/mu[k%96]) for k,x in enumerate(money)),file=f)
    with (dst/(name+'pure.lower')).open('x',encoding='ascii') as f:
        print(*(floor(x*FS/mu[k%96]) for k,x in enumerate(lo)),file=f)
        print(*([0]*96),file=f)
def prices():
    late,err=load('dnewhigh273',96)
    pool('dnew',adaptive,lower,err,late)
    for name,mid,parts,proxy in (
        ('mnew','midMaskexm61r53','',0),
        ('bm1','midMaskexm61r53B','A',0),
        ('bmP','midMaskexm61r53B','A',1),
        ('bP6','midMaskexm61r53B2','A',1),
        ('bP10','midMaskexm61r53B2_10','A',1),
        ('bS10','midMaskexm61r53B2_10','A',2),
        ('bABC','midMaskexm61r53B2_10','ABC',3)):
        late=[F(0)]*384
        low=[F(0)]*384
        err=F(0)
        rest=[F(0)]*96
        major=[mid,'highMaskexh73','blockMask']+['upper'+x+'Mask' for x in parts]
        minor=[] if not proxy else ['blockMaskLower']
        if proxy>=2:
            minor=['midMaskLower10','highMaskLower','blockMaskLowerS']
        if proxy==3:
            minor+=['upper'+x+'MaskLower' for x in parts]
        for k in major:
            a,z=load('classical/'+k,384)
            late=add(late,a)
            err+=z
        for k in minor:
            a,z=load('classical/'+k,384)
            check(not z,k)
            low=add(low,a)
        for x in 'ABC':
            if x not in parts:
                a,z=load('mid'+x+'273',96)
                check(not z,x)
                rest=add(rest,a)
        check(all(0<=x<=y for x,y in zip(low,late)),name)
        pool(name,add(adaptive,late),add(lower,low),err,rest)
        if name=='bABC':
            with (dst/'credit273.fee').open('x',encoding='ascii') as single, \
                 (dst/'bridge273.fee').open('x',encoding='ascii') as joint:
                for x,y,z,(_,_,p) in zip(amount(upper),amount(late),amount(low),cells):
                    print(ceil((x+y)*FS),ceil(err*FS/p),file=single)
                    print(ceil(x*FS),ceil(y*FS),floor(z*FS),ceil(err*FS/p),file=joint)
    print('Built 8 price pairs and two fixed-distortion fee files.')
# NumPy's historical argpartition order varied on ties. The following
# right-hand priority lists fix only the 30 cases that affect a quota.
# Each is checked against the seven largest weights of the reconstructed row.
ties={
'm14':{
    1:(43,139,115,107,67,91,187),308:(166,190,94,262,70,286,382),
    827:(166,190,70,262,286,94,382),897:(69,165,189,93,261,285,381),
    1869:(382,358,262,286,383,359,287),2283:(142,46,38,134,94,190,166),
    2572:(187,379,43,91,259,23,95),2713:(47,23,143,39,215,95,71),
    8536:(143,47,215,95,71,23,191)},
'm22':{
    164:(190,94,166,286,262,70,382),308:(166,190,94,70,286,262,382),
    713:(166,190,94,286,262,382,358),827:(166,190,94,286,70,262,382),
    1841:(190,166,94,286,262,70,382)},
'am14':{
    1:(43,139,115,107,67,91,187),221:(189,69,93,61,165,181,285),
    358:(382,262,286,358,359,383,287),422:(186,162,154,250,282,66,378),
    425:(166,190,70,94,262,286,382),495:(69,165,93,189,261,381,357),
    701:(47,239,191,335,143,215,287),798:(237,333,189,285,141,45,381),
    845:(185,257,281,89,377,353,161),1095:(189,165,69,61,93,181,285),
    1166:(191,95,183,167,71,159,287)},
'am22':{
    164:(190,94,166,286,262,70,382),311:(166,190,94,286,262,382,358),
    422:(154,346,58,258,250,66,378),425:(166,190,94,286,70,262,382),
    736:(187,163,179,91,67,83,379)}}

def pair_rest(v,M):
    # Diagonal first, then pair the residual left and right margins in order.
    a,b=v
    for i in a.keys() & b.keys():
        t=min(a[i],b[i])
        M[i,i]+=t
        a[i]-=t
        b[i]-=t
    ja,jb=iter(sorted(i for i,x in a.items() if x)),iter(sorted(i for i,x in b.items() if x))
    i=next(ja,None)
    j=next(jb,None)
    while i is not None and j is not None:
        t=min(a[i],b[j])
        M[i,j]+=t
        a[i]-=t
        b[j]-=t
        if not a[i]: i=next(ja,None)
        if not b[j]: j=next(jb,None)
    check(not any(a.values()) and not any(b.values()),'unbalanced residual')
def reduce_hub(ref,k,v,M,J):
    gross=sum(v[0].values())
    check(gross==sum(v[1].values()),(ref,k,'imbalance'))
    if ref=='p14':
        if gross>15_000_000_000:
            J.append(v)
            return
    elif gross>500_000_000:
        picked=[sorted(row,key=lambda i:(-row[i],i))[:7] for row in v]
        if k in ties[ref]:
            alt=ties[ref][k]
            check(len(set(alt))==7 and [v[1][i] for i in alt]==[v[1][i] for i in picked[1]],
                  (ref,k,'tie mismatch'))
            picked[1]=alt
        amount=min(sum(row[i] for i in ids) for row,ids in zip(v,picked))
        sub=[]
        for row,ids in zip(v,picked):
            left=amount
            a={}
            for i in ids:
                take=min(left,row[i])
                if take: a[i]=take
                row[i]-=take
                left-=take
            check(left==0,'quota')
            sub.append(a)
        J.append(sub)
    pair_rest(v,M)
def hub_data(ref):
    one=ref=='p14'
    size=96 if one else 384
    refname=ref[1:] if ref.startswith('a') else ref
    r=list(rows(root/'graphs'/f'rank{refname}.in'))
    check(len(r)==size//48 and all(len(t)==96 and min(t)>=0 for t in r),refname)
    W=[sum(r[s::2],[]) for s in range(2)]
    check(all(sum(a+b)<=10**14 for a,b in zip(r[::2],r[1::2])),'rank weight bound')
    file=external(('qhub' if one else 'qmask')+ref+'.out')
    M=defaultdict(int)
    J=[]
    with file.open(encoding='ascii') as f:
        def numbers():
            return list(map(int,next(f).split()))
        stats=[numbers() for q in Q]
        check([a[0] for a in stats]==list(Q) and all(len(a)==6 and min(a)>=0 for a in stats),file)
        gross,flow=numbers()
        check(gross==sum(a[2] for a in stats) and flow==sum(a[3] for a in stats),file)
        L=sum((numbers() for _ in range(size//96)),[])
        U=sum((numbers() for _ in range(size//96)),[])
        check(len(L)==len(U)==size and all(0<=a<=b for a,b in zip(L,U)),file)
        check(sum((a+b)*c for a,b,c in zip(*W,U))==gross,(file,'payment'))
        if one:
            for i in range(96):
                row=numbers()
                check(len(row)==96 and min(row)>=0,file)
                for j,x in enumerate(row):
                    if x: M[i,j]=x
            for k,line in enumerate(f):
                q,*record=map(int,line.split())
                check(q in Q and len(record)==192 and min(record)>=0,'96-cell bucket')
                v=[{i:z for i,z in enumerate(record[s:s+96]) if z} for s in (0,96)]
                reduce_hub(ref,k,v,M,J)
        else:
            for line in f:
                if line.startswith('buckets '):
                    count=int(line.split()[1])
                    break
                i,j,z=map(int,line.split())
                check(0<=i<size and 0<=j<size and z>0,'pair indices')
                M[i,j]+=z
            else:
                raise ValueError('missing bucket section')
            for k in range(count):
                it=iter(numbers())
                check(next(it) in Q,'bucket prime')
                v=[]
                for _ in range(2):
                    row={}
                    n=next(it)
                    check(0<n<=size,'sparse length')
                    for _ in range(n):
                        i,z=next(it),next(it)
                        check(0<=i<size and i not in row and z>0,'sparse cell')
                        row[i]=z
                    v.append(row)
                check(next(it,None) is None,'sparse tail')
                reduce_hub(ref,k,v,M,J)
            check(not f.read().strip(),'trailing buckets')
    H=[[0]*size for _ in range(2)]
    for (i,j),z in M.items():
        H[0][i]+=z
        H[1][j]+=z
    for v in J:
        for s,row in enumerate(v):
            for i,z in row.items(): H[s][i]+=z
    for s in (0,1):
        check(sum(H[s])==flow,(ref,'flow conservation'))
        for i in range(size):
            check(H[s][i]*(PS//FS)*WS*N<=W[s][i]*L[i],(ref,'capacity',i,s))
    return W,L,U,M,J
def matrix(ref,data,source,name):
    W,L,U,M,J=data
    is_adaptive=ref.startswith('a')
    late,err=load(source+'high273',96)
    size=len(L)
    cuts=[]
    if is_adaptive:
        check(L==U and size==384,ref)
        money=[ceil(x*FS/mu[i%96]) for i,x in enumerate(adaptive)]
        rates=[ceil(x*FS/m) for x,m in zip(late,mu)]
        for i,x in enumerate(U):
            selected=min(money[i],ceil(F((x+21*1_500_000)*FS,PS)))
            residue=money[i]-selected
            cuts.append((i,i,residue,residue))
    else:
        base=raw(upstream('additive/early_100.txt'),96,True)[0]
        joined=add(late,[F(ceil(x*10**16),10**16) for x in base])
        if upstream(source+'all273.txt').is_file():
            check((joined,err)==load(source+'all273',96),source+' early and late composition')
        rates=[ceil((x/m-F(sum(L[i::96]),PS))*FS) for i,(x,m) in enumerate(zip(joined,mu))]
        money=[ceil(F(x*FS,PS)) for x in U]
    check(min(rates+money)>=0 and max(rates+money)<10**18,name)
    def unit(s,i,v):
        check(W[s][i]>0 and v>0,'zero reference denominator')
        return v*WS*N//W[s][i]
    for (i,j),x in sorted(M.items()):
        if x:
            cuts.append((i,j,unit(0,i,x),unit(1,j,x)))
    total=[[0]*size for _ in range(2)]
    with (dst/(name+'.integer')).open('x',encoding='ascii') as f:
        print(size//96,len(cuts),len(J),file=f)
        print(*(ceil(err*FS/m) for m in mu),file=f)
        print(*rates,file=f)
        print(*money,file=f)
        for i,j,a,b in cuts:
            total[0][i]+=a
            total[1][j]+=b
            print(i,j,a,b,file=f)
        for v in J:
            for s,side in enumerate(v):
                row=[]
                for i,x in sorted(side.items()):
                    price=unit(s,i,x)
                    total[s][i]+=price
                    row.extend((i,price))
                print(len(side),*row,file=f)
        check(all(0<=x<=y for side in total for x,y in zip(side,money)),name+' rounded capacity')
    print(name,'cuts',len(cuts),'hubs',len(J))
def matrices():
    for ref,versions in (
            ('p14',[('cur','p14'),('right','rightp14')]),
            ('m14',[('cur','small14'),('right','rights14')]),
            ('m22',[('right','rights22')]),
            ('am14',[('right','rightam14'),('deep','deepam14')]),
            ('am22',[('right','rightam22'),('deep','deepam22')])):
        data=hub_data(ref)
        for source,name in versions:
            matrix(ref,data,source,name)
if stage in ('check','core'):
    check_base()
    if stage=='check' and ((dst/'sizeB13.lin').is_file() or
                           (prior and (prior/'sizeB13.lin').is_file())):
        check_linear()
elif stage=='prices':
    prices()
elif stage=='linear':
    check_linear()
elif stage=='matrices':
    matrices()
else:
    raise ValueError(stage)
PY
}
for part in "${plan[@]}"; do
    printf '\n[%s]\n' "$part"
    case $part in
        core) core_tables ;;
        check) text_stage check ;;
        prices) text_stage prices
                check_text "$dst/"*pure.integer "$dst/"*pure.lower "$dst/credit273.fee" "$dst/bridge273.fee" ;;
        parity) parity_tables ;;
        flows) flow_tables ;;
        matrices) text_stage matrices
                  check_text "$dst/"{p14,small14,rightp14,rights14,rights22,rightam14,rightam22,deepam14,deepam22}.integer ;;
        fixed-bank) bank_tables fixed ;;
        shift-bank) bank_tables shift ;;
        fixed-pack) fixed_pack ;;
        shift-pack) require_vector; fold_pack shift ;;
        pack384) require_vector; fold_pack 384 ;;
        fixed-extra) extra_tables fixed ;;
        shift-extra) extra_tables shift ;;
        linear) compile "$bin/far273" far273.cpp
                "$bin/far273" 10000000000000 "$dst/sizeB"
                series "$dst/sizeB" lin
                check_text "$dst/"sizeB*.lin
                text_stage linear ;;
        tools) tools_stage ;;
    esac
done
printf '\nCompleted: %s\n' "${plan[*]}"
