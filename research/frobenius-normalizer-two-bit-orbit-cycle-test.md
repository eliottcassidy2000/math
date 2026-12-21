# The full Jordan normalizer fixed-point test reduces to two bits

The [depth-eight](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/frobenius-depth-eight-unmarked-jordan-generator-census.md) and [depth-sixteen](https://github.com/eliottcassidy2000/math/blob/1120e092c2fe51b64c19f9269820548e5a46d373/research/euler-frobenius-depth-sixteen-unmarked-jordan-generator-census.md) results used linear equations in every Jordan-orbit sign. In fact one can eliminate all these variables **uniformly at every depth**, without row reduction. This gives an exact fixed-point count for each affine normalizer element using only its signed cycles on the set of direction orbits. At depth sixteen it separates the seven odd-power types into two genuinely different failures.

## Lock the relay before reading the cycles

Work with a spanning nonbipartite repaired support, fixed Jordan lift ρ, and a relabeling P taking J to J^k with k odd. Let g be any extension lift of P. The lifts gρ and ρ^k g differ by a character D(x); both cover the same linear map. Twisting g by a character χ changes their difference by χ(tx). Crucially D(v)=0 on v=t^(n−1): P fixes v, and the Jordan sign on that fiber raised to odd k is unchanged. Thus solve χ(t^i)=D(t^(i−1)) for 1≤i<n. The only ambiguity is b·x₀, the constant-address bit. This normalization is necessary for a chart symmetry even if it reverses globally: at the positive root, conjugating a pure Jordan lift by a reversing chart lift is again pure, and the two signed permutations over J^k must agree because their ratio is a root-fixed diagonal symmetry. There is no remaining arbitrary linear character after this step.

Choose an origin in each Jordan orbit of directions, and propagate its sign with ρ. For each orbit O the normalized g carries its free orientation bit to that of P(O), plus a known sign α_O. A global converse choice ε and residual twist b add ε+b·p_O, where p_O is the constant bit of its directions. That bit is constant along a P-cycle. For each cycle C of orbits, of length l,
```
Σ_(O∈C) α_O = (l mod 2)(ε+b·p_C).
```
These are necessary and sufficient. An even cycle must have even sign; within either p=0 or p=1, every odd cycle must have the same sign. For fixed ε, each consistent choice of b gives 2^(number of cycles) assignments before the two-element residual orientation gauge. Distinct choices of b do not count the same assignment because a spanning support meets p=1. Thus the exact fixed count for fixed ε is that power of two, divided by two, times the number of allowable b. This is a two-bit consistency problem even when the number of orientation variables is enormous.

## Depth-sixteen classification by shortest witness

For each k, the number of relabelings of that type and a shortest *even-cycle* obstruction, or the pair of odd cycles when no even obstruction exists, is:
```
k=1:  8 two-cycles; 7 opposite-sign odd pairs (not counting identity)
k=3: 16 four-cycles
k=5: 16 four-cycles
k=7: 16 two-cycles
k=9: 16 two-cycles
k=11: 16 four-cycles
k=13: 16 four-cycles
k=15: 16 opposite-sign odd pairs
```
All the odd-pair conflicts here occur in p=0. Both cycles in those pairs can be chosen to be fixed orbits (the minimum-size choice). For example k=1,a=1027 fails on the fixed orbits represented by 128 and 448; k=1,a=1233 fails on the two-cycle represented by 176 and 4016. Thus the difference between the k=15 and k=7 failures is structural: the former compares two fixed reports in the same binary lane, whereas the latter returns one report to its negative. This is more information than a failed matrix rank. The cycle test is general; the above census is still finite-depth.

The exact replay below tests the cycle categories and does not solve a linear system in the 2048 orbit variables. It is the cycle-holonomy form of marked gluing: a common relay first, then a loop sum, then the two-bit compatibility test. This relates Mac Lane coherence, the Ferrers two-lane carry, and the Rule 90 / K₄ XOR distinction between a closed two-cycle and two independent fixed reports.

```js
const n=16,N=1<<n,M=N-1,E=Array.from({length:n},(_,i)=>1<<i);
const par=x=>{x^=x>>>8;x^=x>>>4;return 0x6996>>(x&15)&1};
function mul(x,y){let a=0;while(y){if(y&1)a^=x;x=x<<1&M;y>>>=1}return a}
function subst(x,s){let a=0,y=1;while(x){if(x&1)a^=y;y=mul(y,s);x>>>=1}return a}
let F=1;for(let i=1;i<n/2;i++)F=mul(F,3);F=mul(F,1^mul(4,M));
const B=(i,j)=>(mul(mul(F,subst(E[i],M^1)),E[j])>>(n-1))&1;
const rows=E.map((_,i)=>E.reduce((z,_,j)=>z|((j>i?B(i,j):j===i&&i>0?B(i-1,i):0)<<j),0));
function C(x,y){let a=0;while(x){let i=31-Math.clz32(x&-x);a^=par(rows[i]&y);x&=x-1}return a}
function form(P){const R=E.map((x,i)=>E.reduce((z,y,j)=>z|((j>i?(C(P(x),P(y))^C(x,y)):0)<<j),0));return x=>{let a=0,y=x;while(y){let i=31-Math.clz32(y&-y);a^=par(R[i]&x);y&=y-1}return a}}
const q=Uint8Array.from({length:N},(_,x)=>C(x,x)),S=Array.from({length:N},(_,x)=>x).filter(x=>q[x]&&(x&-x)!==1<<(n/2));
const J=x=>mul(3,x),powers=[1];for(let i=1;i<n;i++)powers.push(J(powers.at(-1)));
const j0=form(J),hj=x=>j0(x)^(x>>(n-1)),O=new Int32Array(N).fill(-1),z=new Uint8Array(N),rep=[];
for(const x of S)if(O[x]<0){let y=x,h=0;do{O[y]=rep.length;z[y]=h;h^=hj(y);y=J(y)}while(y!==x);if(h)throw Error("lift");rep.push(x)}
const stats={};let census=0;
for(let k=1;k<n;k+=2){const s=E.map(x=>subst(x,powers[k]^1));for(let a=1;a<N;a+=2){
 if(powers.some(g=>mul(a,g)<a))continue;
 const PB=s.map(x=>mul(a,x));if(PB.some((x,i)=>q[x]!==q[E[i]]))continue;
 let okay=true;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(q[PB[i]^PB[j]]!==q[E[i]^E[j]])okay=false;
 if(!okay)continue;census++;if(k===1&&a===1)continue;
 const P=x=>{let a=0;while(x){a^=PB[31-Math.clz32(x&-x)];x&=x-1}return a},hp=form(P);
 function jpow(x){let a=0;for(let i=0;i<k;i++){a^=hj(x);x=J(x)}return a}
 const D=x=>hj(x)^hp(J(x))^hp(x)^jpow(P(x));if(D(E[n-1]))throw Error("deepest vector");
 let chi=0;for(let i=0;i<n-1;i++)chi|=D(E[i])<<(i+1);
 const seen=new Uint8Array(rep.length),odd=[0,0];let min=Infinity;
 for(let i=0;i<rep.length;i++)if(!seen[i]){let j=i,b=0,l=0;do{seen[j]=1;l++;const x=rep[j],y=P(x);b^=hp(x)^par(chi&x)^z[y];j=O[y]}while(j!==i);
  if(l&1)odd[rep[i]&1]|=1<<b;else if(b)min=Math.min(min,l);
 }
 let type=Number.isFinite(min)?"even"+min:odd[0]===3?"odd0":odd[1]===3?"odd1":"unresolved";
 (stats[k]??={})[type]=((stats[k]??{})[type]||0)+1;
}}
const expected={1:{odd0:7,even2:8},3:{even4:16},5:{even4:16},7:{even2:16},9:{even2:16},11:{even4:16},13:{even4:16},15:{odd0:16}};
if(census!==128||S.length!==32768||rep.length!==2048||JSON.stringify(stats)!==JSON.stringify(expected))throw Error(JSON.stringify(stats));
```
