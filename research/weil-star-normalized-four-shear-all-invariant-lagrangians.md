# All invariant first Lagrangians of the normalized star: 222,615

2026-12-22. Exact classification and count over C(s) for [Gauss's normalized four-shear star specialization](https://github.com/eliottcassidy2000/math/blob/d5f40c88ab125e788356f0affeff42e8b404e7be/research/gauss-star-normalized-mod4-four-shears-invariant-lagrangian.md). Gauss constructed one invariant 17-plane; here we count every such plane, including its exact position relative to [the top socle S=4K](https://github.com/eliottcassidy2000/math/blob/6da090f00494140521caeb241b74980d34c7ab39/research/weil-kummer-genus17-generic-monodromy-top-socle-and-second-quotient-lines.md). This is the monic normalized complex function-field family, not Heraclitus's related arithmetic normalization and not the count for arbitrary independent twists.

## 1. Canonical four-block split

Use the same five finite labels ABC, R,S, with character supports T of size at least three (add infinity for odd size). Let A0=N_AB, B0=N_AC, C0=N_RS, D0=E+N_BC, where E is the odd-support identity. D0²=E, so N_BC=D0+D0² is available in the generated algebra. The operator P=A0 B0+B0 A0 is the identity on the triangle plane ABC in each of the four supports containing ABC (in the full block take only that plane), and zero elsewhere. Indeed on a common triangle plane the two named pair vectors pair to 1, and on any other block at least one transvection is zero. Thus P is a self-adjoint projection commuting with all four shears; E is a second commuting self-adjoint projection. These split the carrier orthogonally into the two triangle isotypic pieces (each dimension4), an odd remaining piece dimension20, and an even remaining piece dimension6. Any common invariant Lagrangian decomposes along these projectors and must be Lagrangian in each summand.

The two triangle generators generate the full two-by-two matrix algebra on either copy of a triangle plane. Each parity class therefore has the form of a common simple 2-space tensored with a 2-dimensional multiplicity space. The symplectic form is the alternating triangle form times the identity dot product on the multiplicity space. A stable Lagrangian must be the simple 2-space tensored with a dot-isotropic line. Over F2 the only such line is span(1,1). Hence **both triangle diagonals are forced**, not merely one construction.

In the even remaining piece there are three 2-planes, with supports ABRS, ACRS, BCRS. Their selected lines are the AB, AC, BC classes (equal to the complementary RS class). In this summand three independent nilpotents each map the complementary coordinate of its one plane to its chosen line. Any stable Lagrangian must project trivially to the three complementary coordinates: the square of each coordinate of a projected vector must vanish by isotropy and invariance. Hence the three vertical lines are forced.

The odd remaining piece consists of ten 2-planes, in four named groups of dimensions 2,2,2,4 (counting planes):
- ABR, ABS;
- ACR, ACS;
- BCR, BCS;
- ARS,BRS,CRS, plus the residual RS plane of the full support ABC RS.

In each group the corresponding pair nilpotent is the simultaneous map X->Y with identity matrix on its group, zero on the others. Each plane has a symplectic frame x,y, the chosen pair class y. This follows directly from the support lists. Other operator actions here are scalar identities or zero.

## 2. Count using a nonalternating dot-product tail

Write the odd piece as X⊕Y, paired by the standard dot product, dim X=10. For a Lagrangian H0 let W be its projection to X; its vertical intersection is W^ann. It is invariant under all shears precisely when the projection of W to each of the four groups is totally isotropic for that group's ordinary symmetric dot product. Indeed applying the named nilpotent gives its projected coordinates in Y, which must lie in W^ann. Conversely this test is sufficient for every lift of W. A W of dimension m admits exactly 2^(m(m+1)/2) symmetric graph lifts, since the quotient Y/W^ann is dual to W.

The three two-coordinate dot spaces have unique maximal isotropic line span(1,1). Thus their combined projection is a fixed 3-space. In the four-coordinate RS dot space, all isotropic vectors are the even words; this 3-space has radical span(1111). There are seven isotropic lines and three isotropic planes (all contain the radical, one for each line in the nonsingular 2-dimensional quotient). No dimension3 is isotropic.

Let d be the dimension of the projection onto the RS group and k the dimension of the kernel of that projection from W. Choose the allowed RS subspace in b_d=(1,7,3) ways; choose kernel of dimension k in the 3-space in [3 k]_2 ways. The W's with these two marks are graphs into the 3-space modulo their kernel, in 2^(d(3-k)) ways. Hence the complete count is

    sum_(d=0)^2 sum_(k=0)^3 b_d [3 k]_2
           2^(d(3-k)+(d+k)(d+k+1)/2) = 222615.

The forced diagonal and even pieces have multiplicity one. By odd projection dimension m=0,1,2,3,4,5 counts are respectively
    1,126,3160,27840,93184,98304.
The underlying number of distinct W's is 988. These are marked first quotients over C(s) having entirely rational second 2-torsion. They are not unmarked isomorphism classes of abelian varieties or counts of complete rational chains.

## 3. The actual top-socle intersection

We enumerated the 988 projection spaces and all 222,615 symmetric lifts in the actual 34-dimensional branch class representation. For a=dim(H intersect S) with S the span of the ten total pair vectors, the exact counts are:

| m | a=4 | a=5 | a=6 | a=7 |
|--:|--:|--:|--:|--:|
|0|1|0|0|0|
|1|119|7|0|0|
|2|2740|413|7|0|
|3|23156|4480|203|1|
|4|75936|16268|966|14|
|5|79296|17808|1176|24|
|total|181248|38976|2352|39|

All other intersection dimensions are absent. This is a finite exact classification of the normalized generic monodromy regime. In particular the most common first quotient which has FULL second torsion rational has a=4, not the geometric uniform first-choice mode a=0 and not the complete-chain mode a=6. Because S=4K, these exact counts give the residual Smith type in each stratum immediately: (8)^(9-a)(4)^(8+a)(2)^(8+a). The next-stage rationality still needs mod-eight displacement data.

## 4. Fresh historical mechanisms

- [Euler's 19-lane residual radical](https://github.com/eliottcassidy2000/math/blob/45c5a01a2fed48cd149fc3ce08e77ec224508a3b/research/euler-elliptic-nineteen-lane-residual-radical.md) illustrates how a smaller punctured dot space has a named radical, which determines an exact local extension law; here the four-plane grouping produces the three choices above.
- [Symmetric Grassmannian pencil](https://github.com/eliottcassidy2000/math/blob/45c5a01a2fed48cd149fc3ce08e77ec224508a3b/05-knowledge/results/euclid_symmetric_grassmannian_pencil_moment_coupling_20261211.md) motivates counting symmetric graphs and their marked kernel/orthogonality constraints rather than arbitrary matrices.
- [Jordan clocks and commuting packets](https://github.com/eliottcassidy2000/math/blob/45c5a01a2fed48cd149fc3ce08e77ec224508a3b/research/nemenyi-jordan-clock-commuting-packets.md) distinguishes a commuting top-power receipt from actual shared carriers. Here the named independent operators, not their single sum, force the four-group split.

## Exact enumeration (JS)

The finite check below constructs actual branch pair classes in the even-subset/complement model, does not identify W or H by their dimensions, forms the symmetric lifts and counts the rank of H+S for each. All additions are binary.

```js

const par=x=>{let a=0;while(x){x&=x-1;a^=1}return a},pop=x=>{let a=0;while(x){x&=x-1;a++}return a};
let blocks=[],shift=0;
for(let t=0;t<32;t++)if(pop(t)>=3){let a=[];for(let i=0;i<5;i++)if(t>>i&1)a.push(i);if(a.length%2)a.push(5);let dim=a.length-2;blocks.push({t,a,dim,shift});shift+=dim}
function vb(b,m){if(m>>b.a.at(-1)&1)for(let k of b.a)m^=1<<k;let x=0;for(let k=0;k<b.dim;k++)if(m>>b.a[k]&1)x|=1<<k;return x}
const bp=(x,y)=>par(x&y)^(par(x)&par(y));
function v(t,m){let b=blocks.find(x=>x.t===t);return BigInt(vb(b,m))<<BigInt(b.shift)}
let force=[v(7,3)^v(31,3),v(7,5)^v(31,5),v(15,3)^v(23,3),v(15,5)^v(23,5)];
let odd=[],even=[];
for(let b of blocks){let t=b.t;if((t&7)===7&&t!==31)continue;let p=pop(t&7)===2?t&7:24;if(t===31)p=24;let y=vb(b,p),x=0;
for(let z=1;z<1<<b.dim;z++)if(bp(z,y)&& (t!==31||!bp(z,vb(b,3))&&!bp(z,vb(b,5)))){x=z;break}
if(!x)throw Error(t);
let rec={t,y:BigInt(y)<<BigInt(b.shift),x:BigInt(x)<<BigInt(b.shift),g:pop(t&7)===2?t&7:24};if(pop(t)%2)odd.push(rec);else even.push(rec)}
odd.sort((x,y)=>x.g-y.g||x.t-y.t);if(odd.map(x=>x.g).join()!=='3,3,5,5,6,6,24,24,24,24')throw Error('odd groups');
force.push(...even.map(x=>x.y));
const rankB=A=>{let p=new Map();for(let x of A){while(x){let h=x.toString(2).length-1;if(p.has(h))x^=p.get(h);else{p.set(h,x);break}}}return p};
let S=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let m=(1<<i)|(1<<j),z=0n;for(let b of blocks)if((b.t&m)===m)z^=v(b.t,m);S.push(z)}if(rankB(S).size!==9)throw Error('S');
function span(bs){let a=[0];for(let x of bs)a.push(...a.map(y=>y^x));return a}
function spaces(n){let Q=new Map([['0',[]]]);for(let i=1;i<(1<<n);i++)for(let bs of [...Q.values()]){let a=span(bs);if(a.includes(i))continue;let z=[...a,...a.map(y=>y^i)].sort((x,y)=>x-y).join(',');if(!Q.has(z))Q.set(z,[...bs,i])}return [...Q.values()]}
let UU=spaces(3),DD=spaces(4).filter(bs=>bs.every(x=>bs.every(y=>!par(x&y))));
function low(vv){let z=0;for(let i=0;i<3;i++)if(vv>>i&1)z|=3<<(2*i);return z}
function phys(z,k){let y=0n;for(let i=0;i<10;i++)if(z>>i&1)y^=odd[i][k];return y}
let dist=Array.from({length:6},()=>Array(10).fill(0)),cnt=0,wcnt=0;
for(let U of UU)for(let D of DD){let Us=span(U),reps=[];for(let x=0;x<8;x++)if(x===Math.min(...Us.map(y=>y^x)))reps.push(x);
let choices=1;for(let x of D)choices*=reps.length;
for(let zz=0;zz<choices;zz++){let q=zz,W=U.map(low);for(let x of D){let c=reps[q%reps.length];q=Math.floor(q/reps.length);W.push((x<<6)^low(c))}
let m=W.length,ann=[],AB=new Map(),duals=Array(1<<m).fill(-1);for(let x=0;x<1024;x++){let code=0;for(let i=0;i<m;i++)code|=par(x&W[i])<<i;if(duals[code]<0)duals[code]=x;if(!code){let y=x;while(y){let h=31-Math.clz32(y);if(AB.has(h))y^=AB.get(h);else{AB.set(h,y);ann.push(x);break}}}}
if(ann.length!==10-m)throw Error('ann');let base=rankB([...force,...ann.map(x=>phys(x,'y')),...S]);let X=W.map(x=>phys(x,'x'));let mats=1<<(m*(m+1)/2);wcnt++;
for(let bits=0;bits<mats;bits++){let cols=Array(m).fill(0),pos=0;for(let i=0;i<m;i++)for(let j=i;j<m;j++,pos++)if(bits>>pos&1){cols[i]|=1<<j;cols[j]|=1<<i}
let P=new Map(base);for(let i=0;i<m;i++){let x=X[i]^phys(duals[cols[i]],'y');while(x){let h=x.toString(2).length-1;if(P.has(h))x^=P.get(h);else{P.set(h,x);break}}}
let a=26-P.size;if(a<0||a>9)throw Error('a');dist[m][a]++;cnt++;
}
}}
text({cnt,wcnt,dist});

```

The result is specialized to Gauss's four marked geometric shear operators. Heraclitus's arithmetic untwisted model may have a different split; the count cannot simply be transported to it without checking the actual generators. No Erdős proof or Galois-rational complete chain count is asserted.
