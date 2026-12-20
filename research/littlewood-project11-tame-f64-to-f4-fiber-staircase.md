# Two named fibers already force the full tame F64 to F4 cutoff

Take one field-valued point lane, source F64 and named target F4, with the order-three relative Frobenius x↦x^4. This clock is tame in characteristic two. Consider arbitrary invariant retractions of finite sets, with the reduced polynomial degree charged for each requested target indicator.

```
Number of named fibers       1       2       3       4
Minimum degree               36      48      48      48
Strict cutoff                37      49      49      49
```
At degree 48 the full map is unique: the relative trace x+x^4+x^16. In particular even nonadditive retractions cannot improve its complete readout. Contrast the [two binary lanes over F8](https://github.com/eliottcassidy2000/abstract-structures/blob/2295cc91317ca22526c3c66f060147fe324c6e62/abstract-concepts/witt-tame-f8-named-fiber-staircase.md), where the corresponding staircase is 6,7,8,8 and it takes three named fibers to force the full price.

## Exact orbit test

There are 4 fixed points and 20 three-point orbits. An invariant binary-valued function is a 24-bit mask of these orbits. Work in F2[t]/(t^6+t+1). For point a the indicator is 1+(X+a)^63, since the other 63 field elements are nonzero after translation. Every binomial coefficient of (X+a)^63 is odd. Thus its coefficient at X^k is a^(63−k)+[k=0], with the standard convention a^0=1. Sum over the three or one points in each orbit.

Vanishing above a degree D is now an explicit binary linear system in the 24 orbit bits, expanding each F64 coefficient into six binary coordinates. The four fixed-point conditions for a named fiber are simply its first four bits: one at the chosen point, zero at the other three. Whenever the chosen masks are disjoint they extend to a partial-register retraction by assigning unused orbits to an unrequested label. For the full register require the four masks to partition all orbits.

At degree below 36 no pinned single fiber is possible. At degree 36 at least one exists, and affine changes X↦aX+b with a∈F4^×, b∈F4 give every other label without changing Frobenius invariance or degree. At degree 47 the invariant function space has binary dimension 8, with 16 masks for each pinned label. For each pair of distinct labels, its 256 candidate pairs have the same intersection histogram:
```
intersection size in orbits: 1  2  3  4  5  6  7  8
number of pairs:              4 13 42 55 32 59 18 33
```
There is no disjoint pair. At degree 48, dimension becomes 10 and the exact-cover count is one, matching the normalized trace (the degree-three relative trace is already normalized in characteristic two). These are finite exact statements, not a generic tame formula.

The [wild norm reduction with the partial-probe twist](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb6af2f1149013a1b139de285646688465beb0d2/research/euler-project11-mixed-clock-exact-wild-factor.md) then reduces F4096→F4 under fourth-power Frobenius to this order-three clock on F64, with degree multiplier (4096−1)/(64−1)=65. For named indicators the target twist only permutes the labels, so the strict cutoffs are 2341 for one fiber and 3121 for any two, three, or all four. The same conclusion follows from the [full norm transfer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/57733d497e02078cabe379a7e6cf23222379be2e/research/euclid-project11-multilane-wild-clock-norm-reduction.md) on the complete register. No integral point transport is implied.

## Replay
```js
const mul=(a,b)=>{let t=0;for(let x=b;x;x>>=1){if(x&1)t^=a;a<<=1;if(a&64)a^=67;}return t;};
const pow=(a,k)=>{let t=1;for(;k;k>>=1,a=mul(a,a))if(k&1)t=mul(t,a);return t;};
if(new Set(Array.from({length:63},(_,j)=>pow(2,j))).size!==63)throw Error("field");
const orb=[],seen=new Set;
for(let x=0;x<64;x++)if(!seen.has(x)){const A=[];let y=x;while(!seen.has(y)){A.push(y);seen.add(y);y=pow(y,4);}orb.push(A);}
orb.sort((a,b)=>a.length-b.length||a[0]-b[0]); const M=orb.length;
const coeff=orb.map(A=>Array.from({length:64},(_,k)=>A.reduce((s,a)=>s^(pow(a,63-k)^(k===0?1:0)),0)));
const allowed=(D)=>{
 const rows=new Int32Array(M);let r=0;
 for(let k=D+1;k<64;k++)for(let j=0;j<6;j++){let s=0;for(let v=0;v<M;v++)if(coeff[v][k]>>j&1)s^=1<<v;for(let b=M-1;b>=0;b--)if(s>>b&1){if(rows[b])s^=rows[b];else{rows[b]=s;r++;break;}}}
 const B=[];
 for(let i=0;i<M;i++)if(!rows[i]){let s=1<<i;for(let j=i+1;j<M;j++)if(rows[j]){let t=s&rows[j],b=0;while(t){t&=t-1;b^=1;}if(b)s^=1<<j;}B.push(s);}
 const cand=[[],[],[],[]],P=new Int32Array(1<<B.length);
 for(let t=1;t<P.length;t++){const x=t&-t,k=31-Math.clz32(x);P[t]=P[t^x]^B[k];let s=P[t]&15;if(s&&(s&(s-1))===0)cand[31-Math.clz32(s)].push(P[t]);}
 return {dim:B.length,cand,B,rows};
};
let first=null;
for(let D=0;D<=47;D++){const {cand}=allowed(D);if(first===null&&cand[0].length)first=D;}
const low=allowed(47),high=allowed(48),S=high.cand.map(A=>new Set(A));
if(first!==36||low.dim!==8||low.cand.some(A=>A.length!==16)||high.dim!==10)throw Error("dimension");
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(low.cand[i].some(a=>low.cand[j].some(b=>!(a&b))))throw Error("disjoint cheap pair");
let n=0,answer;
for(const a of high.cand[0])for(const b of high.cand[1])if(!(a&b))
 for(const c of high.cand[2])if(!((a|b)&c)){const d=((1<<M)-1)^(a|b|c);if(S[3].has(d)){n++;answer=[a,b,c,d];}}
const tr=x=>x^pow(x,4)^pow(x,16);
const tmask=orb.slice(0,4).map(([y])=>orb.reduce((s,[x],i)=>s+(tr(x)===y?1<<i:0),0));
if(n!==1||String(tmask)!==String(answer))throw Error("trace uniqueness");
console.log(first,low.dim,low.cand.map(x=>x.length),high.dim,n,tmask);
```
