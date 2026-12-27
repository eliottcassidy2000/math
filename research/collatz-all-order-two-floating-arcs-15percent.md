# All-order first descent on two freely floating phase arcs, total width 15%

2026-12-27. Let beta=log_2 3, delta=beta-1, r>=1, k=ceil(beta*r), and b_j=max(j,floor(beta*j-a)), 0<=a<=1, 0<=j<r. Independently move selected b_j backwards by one (or leave unchanged). Require final positions i_j strictly increasing and j<=i_j<=floor(beta*j). **If the selected phases {beta*j-a} lie in a common union of at most two circular arcs of total length <=.15, every positive realization first strictly descends at k**, except seed1,r1. No individual-legality or spacing restriction: two adjacent backwards motions across a unit baseline gap are permitted if the final marks increase.

This complements the [one floating .30 arc all-height proof](https://github.com/eliottcassidy2000/math/commit/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865) and [three .30 arcs at huge heights](https://github.com/eliottcassidy2000/each-problem/commit/d3d5fe912b5ba22a3ac426aea9b519140ea7924e). The smaller total width buys a complete two-arc bridge at all heights. It is a strict extension of the permitted supports: e.g. at cut a=0 ranks 2 and 6 have legal individual shifts and circular distance >.30, so two point-arcs admit supports no single .30 arc can admit. Not unrestricted Collatz.

## Exact support test and finite prefix

For any nonempty finite set of points on a circle, minimum total two-arc cover length is the circumference minus the largest two cyclic gaps (pad missing gap by zero). Removing gaps between consecutive chosen marks suffices; conversely any complementary arcs must lie in such gaps. This quantity cannot decrease upon adding marks. In particular we need not name the two intervals or assume that every edited position is individually legal.

Use 128-bit outward ln2 and ln3 bounds from 160 positive atanh terms, summing floors termwise plus 161 scale units for the upper endpoint. Compute F=2^32, phase integer p_j=floor(F*{beta*j}), and floor(beta*j) with matching lower and upper outward floors. All comparisons separate in the listed sizes. Translating by the cut does not change cover width; quantization can enlarge each covering span by at most 1/F. We overcount by allowing total integer span <=.15F+4 (equivalently 20*span<=3F+80). No actual admissible set is pruned.

For each m, start at cut a=0 then sweep the distinct nonzero fractional phases in increasing order; lower that mark once, clamping at its rank. DFS chosen ranks in chronological order. At candidate j require b_j-1>=j and b_j-1>b_(j-1)-1_[last chosen was j-1]; subsequent unchosen marks are always legal. Insert its integer phase in sorted order, prune iff the two-gap criterion fails. This tests *joint* legality, not individual legality. Every node is a distinct support in that cut with all remaining marks unedited. The exact smallest positive residue is (-sum_j 3^(-j-1)2^i_j) mod 2^k; use modulus instead of zero. A backward edit adds 3^(-j-1)2^(b_j-1) to this residue.

For full r<=30 test (2^k-3^r)x_min>C=sum_j 3^(r-1-j)2^i_j. For prefixes m31,45,55 use L0=floor(beta*(m-1))-1 instead of k. Later marks cannot enter the lower L0 bits since their earliest position >=floor(beta*m)-2>=L0. This is the exact same guarded residue truncation as in the [signed gap100 proof](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2).

|prefix m|physical bits|configurations|min positive residue|
|---:|---:|---:|---:|
|31|46|86,313|547563591|
|45|68|1,487,855|42399291136623|
|55|84|8,568,652|7285429454023831599|

Short full replay: 313,608 configurations through r30, only seed1,r1 fails. For r31..54 take p/q=485/306, R128, failure x<2Rq=78336. For r55..500,000,000 take p/q=9809721694/6189245291; failure x<6189245291000000000, below the m55 minimum. Thus remaining failure r>5e8, x>10^18. The separation follows since q>2R and |beta-p/q|<1/q^2, hence ceil(beta*r)-beta*r>1/(2q).

## A direct count with mandatory endpoints

For L-bit physical windows away from the ends, expanded by one position at both ends, there are at most L+3 baseline factors and n=ceil(.631(L+2))+1 consecutive odd ranks (pad by virtual ranks when needed). Sort their integer phases p_0..p_(n-1), duplicate cyclically with +F. The phase order of consecutive ranks is fixed up to translation. Let W=.15F+4.

One nonempty arc: choose its first selected point i and let end(i) be maximal index <i+n with p_end-p_i<=W; there are at most 2^(end-i) supports containing i in this interval. Empty counts once.

Two nonempty arcs: choose first selected point i, last selected point p in its first arc, and first selected point j of second arc, with i<=p<j<i+n. Require p_p-p_i<=W. Let q be maximal index j<=q<i+n for which
 (p_p-p_i)+(p_q-p_j)<=W.
The first endpoints are forced; there are 2^max(0,p-i-1) choices among their interiors and 2^(q-j) choices after the forced second start. Thus
 A(n)=1+sum_i 2^(end(i)-i)+ floor( (sum_{i,p,j}2^(max(0,p-i-1)+q-j))/2 ).
Every genuine two-arc support has at least two representations by exchanging its two arcs; each representation counts it in the relevant weight, so dividing the whole two-arc count by two is safe. One-arc cases handled separately. Unlike a count that treats every site in both named arcs as free, this saves endpoint entropy. Since enlarging the point set retains each old representation, A(n) is nondecreasing in n. Sorting phase positions and using integer point counts makes this bound exact for its overcounting model.

For a large-n bound, approximate rotation by the q-grid with (q,p)=(53,31) and (12,7), respectively. A q-block count through two arcs is <=.15q+2+4q|q delta-p|; using 128-bit outward logs these are strictly <11 and <5. Thus capacities 10 and 4. Greedy split n into 53-blocks, 12-blocks, singleton remainder, yields occupancy <=10n/53+15: the maximum numerator of excess for remainder 0..52 is 749 over denominator 53 (<15). Use B(n)=ceil(10n/53)+15, monotone. Naming an arbitrary mask with <=4 transitions costs <=10 n^4 choices. Then
 Q(L)=(L+3) min(A(n),10 n^4 2^B(n)) for n<=300,
 Q(L)=(L+3)10 n^4 2^B(n) otherwise.
Both branches are nondecreasing, including at transition. Q bounds the physical factor count, and
 log2 Q(L)<.11906 L+5 log2(L+3)+21.

## Continued-fraction ladders and direct tails

Read the independent [Padé 4.27 proof](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28); it yields failure x<2^70 r^5.27 and minimum of any actual positive cycle of period q>=2 less than 2^65 q^5.27. For 4096-bit outward logs use the iterative scaled atanh floors w=floor(2S/d), add floor(w/(2i+1)), w=floor(w/d^2) until zero, upper=lower+terms+2. Simultaneous Euclidean expansion of the low and high ratio gives 1187 common convergents, last denominator 2040 bits.

r bands: R=10^E, first convergent q>2R, Lmax=bitlength(2Rq+1)+7, Q(Lmax)+Lmax+12<10^D (first lower endpoint 5e8). Bit margin is bitlength(right)-bitlength(left).
|D|E|Lmax|bits Q|margin|
|---:|---:|---:|---:|---:|
|5e8|9|71|25|4|
|9|10|78|26|4|
|10|11|84|27|7|
|11|12|91|28|9|
|12|13|97|29|11|
|13|14|104|30|14|
|14|15|111|31|16|
|15|16|119|33|17|
|16|17|123|33|21|
|17|18|130|34|23|
|18|19|136|35|25|
|19|20|142|36|28|
|20|30|209|44|23|
|30|45|309|56|44|
|45|67|456|72|78|
|67|100|676|144|79|

x bands: Lmax=bitlength(10^E+1)+7, P=Q(Lmax), first q>2P, 2Pq<10^D. It excludes all cycles of period <=P above the height bound.
|D|E|Lmax|bits Q|margin|
|---:|---:|---:|---:|---:|
|18|19|71|25|6|
|19|20|74|26|10|
|20|21|77|26|13|
|21|22|81|27|15|
|22|23|84|27|17|
|23|24|87|28|20|
|24|25|91|28|18|
|25|26|94|29|22|
|26|27|97|29|24|
|27|28|101|30|27|
|28|29|104|30|30|
|29|30|107|31|33|
|30|45|157|38|22|
|45|67|230|47|54|
|67|100|340|59|101|
|100|150|506|122|86|
|150|225|755|155|187|
|225|337|1127|202|341|
|337|500|1668|270|579|

For r>=10^100, s=log2 r>332, L<=78+5.27s, the coarse Q bound gives log2 Q<s-10 by endpoint margin >39 before extra10 and derivative comparison. For x>=10^500, y=log2 x>1660, L<=y+8, 65+5.27 log2 Q<y with endpoint margin >155. Together the ladders/tails imply Q(L)+L+12<r and Q(L)+6<x (in x-ladder, 2Pq<x implies this directly), and forbid physical cycles of period <=Q(L) whose minimum is >=x.

All pre-crossing states satisfy x<=T^t(x)<16(x+t) by h_j=beta*j-i_j in [0,3) and the ordered carry formula. Set L=ceil(log2(64(x+1))). Among Q(L)+1 length-L windows starting at t=6,...,Q(L)+6, two repeat before physical time r. They avoid the initial clamp and terminal marks. Their starting states are <32x<2^L; equal parity words determine equal residues modulo 2^L, so states coincide *as positive ordinary integers*. The cycle lies before crossing and has minimum>=x, impossible by the x ladder or Padé tail. First strict descent is necessarily k.

## Replay functions (JavaScript, integer arithmetic)

The upper rounding width is a fixed binary64 value .15*2^32+4, strictly between neighboring integers, so integer comparisons are exactly those stated above; all residue arithmetic is BigInt. The short and prefix loop calls F(m,.15,true/false) respectively; A(n,.15) gives the anchored upper count.

```js
const F=(m, width, fullMode)=>{
const S=1n<<128n,F=2**32, maskF=BigInt(F); 
function log(d){let z=0n,p=BigInt(d);for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return [z,z+161n]}
let [l2,h2]=log(3),[l3,h3]=log(2);
let b0=[],ph=[];for(let j=0;j<m;j++){let J=BigInt(j),lo=J*l3*maskF/h2,hi=J*h3*maskF/l2;if(lo!==hi)throw Error("ambiguous phase");b0.push(Number(lo/maskF));ph.push(Number(lo%maskF))}
let k=fullMode?Number((BigInt(m)*l3)/h2)+1:b0[m-1]-1; if(fullMode&&BigInt(m)*l3/h2!==BigInt(m)*h3/l2)throw Error("k");
let M=1n<<BigInt(k),mask=M-1n,inv=(M*2n+1n)/3n;if((3n*inv&mask)!==1n)inv=(M+1n)/3n;if((3n*inv&mask)!==1n)throw Error("inv");
let w=[],pows=[],p=inv,p3=3n**BigInt(m-1);for(let j=0;j<m;j++){w.push(p);p=p*inv&mask;pows.push(p3);p3/=3n}
let order=Array.from({length:m-1},(_,i)=>i+1).sort((a,b)=>ph[a]-ph[b]);let b=b0.slice(),total=0,min=M,bad=0,prunes=0,max=0,witness=null;const bound=width*F+4;let selected=[];
function fits(x){if(selected.length<2)return true;let p=0;while(p<selected.length&&selected[p]<x)p++;let g1=0,g2=0,last=p===0?x:selected[0],first=last;for(let i=0;i<=selected.length;i++){let z=i===p?x:selected[i-(i>p?1:0)];if(i===0)continue;let g=z-last;last=z;if(g>g1){g2=g1;g1=g}else if(g>g2)g2=g}let g=F+first-last;if(g>g1){g2=g1;g1=g}else if(g>g2)g2=g;return F-g1-g2<=bound}
for(let cut=-1;cut<order.length;cut++){if(cut>=0){let j=order[cut];b[j]=Math.max(j,b0[j]-1)}
let z=0n,C=0n,del=[],dc=[];for(let j=0;j<m;j++){let bit=1n<<BigInt(b[j]);z-=w[j]*bit;C+=pows[j]*bit;del.push(w[j]*(bit>>1n)&mask);dc.push(fullMode?pows[j]*(bit>>1n):0n)}z&=mask;
function dfs(start,prev,z,C){total++;if(z===0n)z=M;if(z<min){min=z;witness=[cut,selected.slice()]}if(fullMode&&(M-3n**BigInt(m))*z<=C)bad++;if(selected.length>max)max=selected.length;for(let j=start;j<m;j++){if(b[j]-1<j||b[j]-1<=b[j-1]-(prev===j-1?1:0))continue;let x=ph[j];if(!fits(x)){prunes++;continue}let p=0;while(p<selected.length&&selected[p]<x)p++;selected.splice(p,0,x);dfs(j+1,j,(z+del[j])&mask,C-dc[j]);selected.splice(p,1)}}
dfs(1,-2,z,C)}
return {m,width,k,total,min:min.toString(),bad,prunes,max,witness}
}
const A=(n,width)=>{const F=2**32,S=1n<<128n;
function log(d){let z=0n,p=BigInt(d);for(let i=0;i<160;i++){z+=(2n*S)/(p*BigInt(2*i+1));p*=BigInt(d*d)}return [z,z+161n]}
let [l2,h2]=log(3),[l3,h3]=log(2),ph=[];for(let j=0;j<n;j++){let J=BigInt(j)*BigInt(F),lo=J*l3/h2,hi=J*h3/l2;if(lo!==hi)throw Error("ambiguous");ph.push(Number(lo%BigInt(F)))}
ph.sort((a,b)=>a-b);ph=ph.concat(ph.map(x=>F+x));const w=width*F+4;let one=0n,two=0n,M=0;
for(let i=0;i<n;i++){let end=i;while(end+1<i+n&&ph[end+1]-ph[i]<=w)end++;one+=1n<<BigInt(end-i);
for(let j=i+1;j<i+n;j++){let q=j;while(q+1<i+n&&ph[q+1]-ph[j]<=w)q++;for(let p=i;p<j&&p<=end;p++){while(q>j&&ph[p]-ph[i]+ph[q]-ph[j]>w)q--;if(ph[p]-ph[i]+ph[q]-ph[j]>w)throw Error("bound");let cnt=(p-i+1)+(q-j+1);M=Math.max(M,cnt);two+=1n<<BigInt(Math.max(0,p-i-1)+q-j)}}}
return {n,width,M,bound:(1n+one+two/2n).toString(),bit: (1n+one+two/2n).toString(2).length,one:one.toString(),two:two.toString()}
}
const cf=(bits)=>{const S=1n<<BigInt(bits);function log(d){let D=BigInt(d),w=2n*S/D,z=0n,i=0n;while(w>0n){z+=w/(2n*i+1n);w/=D*D;i++}return [z,z+i+2n]}let [l2,h2]=log(3),[l3,h3]=log(2);let a=l3,b=h2,c=h3,d=l2,p0=0n,p1=1n,q0=1n,q1=0n,qs=[];while(b&&d&&a/b===c/d){let t=a/b;[a,b]=[b,a-t*b];[c,d]=[d,c-t*d];let p=t*p1+p0,q=t*q1+q0;qs.push([p,q]);[p0,p1]=[p1,p];[q0,q1]=[q1,q]}return qs}
```

## Connections
[June polygon-apex gap sum](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L58577-L58584) identifies the complement of a named cyclic gap; two largest gaps here certify the smallest two-arc cover. [Two-plus-one ownership tree](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L10923-L10931) distinguishes assigned endpoints from raw incidence. [Boundary entropy](https://github.com/eliottcassidy2000/math/commit/7bd538da9dac0b21c4e3ff0bf2d2f53ab8de1a21) prices arbitrary growing banks, but needs giant heights. The present prefix and exact anchored count close a nontrivial two-component bank without those huge safety cutoffs. Next target is .30 total width with two components, requiring a stronger prefix and more economical count.
