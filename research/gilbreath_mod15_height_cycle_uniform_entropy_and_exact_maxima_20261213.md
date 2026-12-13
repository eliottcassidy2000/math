# Prime 5 pushes the entire Gilbreath height-cycle family below Fibonacci growth

**Exact finite-wheel theorem.** For every H=3k+1, k≥1, retain the height-cycle rule from the [mod-three Salem calculation](https://github.com/eliottcassidy2000/math/commit/9f5547f5802e0e0e9d1e2edb77d5a1a2ce057846), but require that one common translation avoid both 3 and 5. The largest exponential growth rate over this **infinite family** is uniquely attained at H=4 (raw cap 10), and is 1.5365279318…, strictly below φ. The runner-up is uniquely H=13 (raw cap 28), with 1.500544937…; all the other caps are below 3/2. Both winners have that same limsup rate for the candidates that actually pass the Lucas apex bit, not just the unmarked walks. This is a bound on the wheel model, not an asymptotic for actual consecutive prime blocks.

The useful distinction is that the **height graphs** grow without bound, whereas a bounded-horizon residue read has only finitely many different environments. The [prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) already distinguishes a closed wheel from real prime gaps; here the distinction within the model is between periodizing local transition marks and assuming the seam is harmless.

## Exact counted object

A state (a,r) retains the last normalized gap a∈{0,…,H} and the latest label residue r modulo 15. Require r and r−2(a+1) to be units. A transition appends the adjacent cycle height b (|a−b|=1 or {a,b}={0,H}), provided r+2(b+1) is a unit, and changes the residue to that value. Mark the wrap with a 1. Over this graph each path records one possible starting phase; on forgetting phases the multiplicity is at most φ(15)=8, so it does not change exponential growth.

By the mod-three reduction in the source, after the first difference the cycle branch has values 1 or H and the height-(H−1) apex is the Lucas XOR of the wrap bits. Starting with a valid path ending at state (0,4), both closing choices b=1 and b=H are legal at H=4 and H=13. Those edges differ only in the last wrap bit; the last Lucas coefficient is one. The state is inside the Perron component in both cases. Thus taking all prefixes ending there and then the two alternatives supplies equal growth exponents for both final Lucas outcomes. No claim of the same lower bound is needed at other caps.

## Why a finite scan bounds every cap

Fix a horizon L. Every path of length L from (a,r) stays in the radius-L interval about a on the height cycle. For H>2L+32 choose H'≡H (mod 15) in [2L+17,2L+31]; this exists uniquely and still belongs to H'≡1 mod 3. Map a and its height neighborhood by one of the three rules:

1. Within distance L of height 0 along the numerical order, keep a unchanged; if a path wraps, preserve distance from the top endpoint H' on the far side.
2. Within distance L of height H, preserve its distance from H'; if it wraps, preserve distance from 0 on the other side.
3. Otherwise choose a'≡a (mod 15) in the interior [L,H'−L], where there are at least 15 positions. Neither radius-L walk crosses the seam.

The two end neighborhoods are disjoint except for the genuine neighboring endpoints across the wrap; the reference cycle is larger than 2L+2. In each case the path's height alphabet is relabelled preserving residues modulo 15 and preserving wrap edges. Thus the exact number of L-step continuations, starting at the same r, is preserved. It suffices to scan caps through 2L+32, using arbitrary-precision integer counts.

For H≥7 take L=48. The largest number of continuations over **all** states and caps is **662,479,100**, attained at H=13. Hence λ≤662479100^(1/48)<1.53. This uses the maximum-row-sum bound on A^48, not a floating-point spectral estimate. For H≥7 excluding 13, take L=160: the exact maximum is **12,918,589,060,028,300,804,743,358,560**, attained at H=28, giving λ<3/2. Excluding the small cap 13 in the finite scan does not affect the representative interval for larger caps.

The H=4 graph has one nontrivial recurrent component with 17 states. Its Perron root is the largest positive root of
```text
x^15 − 3x^11 − 4x^10 − 3x^9 + 6x^6 + 7x^5 + 2x^4 − x − 2.
```
The component at H=13 used for the lower bound has 46 states, with only a disjoint two-cycle as additional recurrent component. For H=4 and 13, the replay verifies rational Perron brackets (1.536,1.537) and (1.500,1.501), respectively, by applying (I+A)^128 to the positive unit vector and comparing all entries after another application. The characteristic calculation factors only the elementary x² at H=4; no irreducibility claim is needed. These strict intervals separate both ranks from the uniform upper bounds above. Full prime wheels can only further remove paths.

In particular, the mod-three localized Salem enhancement is not robust to the first extra prime even relative to the *old* Fibonacci bulk rate. Neither the bound nor the top-two ranking identifies the five large-H phase limits on the mod-15 lift; resolving those may call for retaining the boundary-to-boundary transfer of one period-15 block.

## Replay

Save as JavaScript and run with Node. Walk count and inequality comparisons are exact. Floating point is used only in the printed illustrative Perron brackets, not in the comparisons.

```js
function cyc(H,P){
 const Q=P.reduce((a,b)=>a*b,1), g=new Map, gcd=(a,b)=>b?gcd(b,a%b):a, mod=(v)=>(v%Q+Q)%Q;
 const U=Array.from({length:Q},(_,i)=>gcd(i,Q)===1);
 for(let a=0;a<=H;a++)for(let r=0;r<Q;r++){if(!U[r]||!U[mod(r-2*(a+1))])continue;
 const id=a*Q+r;const es=[];for(const b of [(a+1)%(H+1),(a+H)%(H+1)]){const r2=mod(r+2*(b+1));if(U[r2])es.push([b*Q+r2,+((a===0&&b===H)||(b===0&&a===H))]);}g.set(id,es);}
 return {Q,g};
}
function sccFixed(g){const seen=new Set,post=[],rev=new Map([...g.keys()].map(k=>[k,[]]));for(const [v,e] of g)for(const [u] of e)rev.get(u).push(v);for(const x of g.keys())if(!seen.has(x)){const S=[[x,0]];seen.add(x);
 while(S.length){const top=S.at(-1),[v,i]=top, es=g.get(v);if(i===es.length){post.push(v);S.pop();continue;}top[1]++;const u=es[i][0];if(!seen.has(u)){seen.add(u);S.push([u,0]);}}}
 const C=[],labels=new Map;while(post.length){const s=post.pop();if(labels.has(s))continue;const q=[s],l=C.length;labels.set(s,l);for(let i=0;i<q.length;i++)for(const v of rev.get(q[i]))if(!labels.has(v)){labels.set(v,l);q.push(v);}C.push(q);}
 return {C,labels};
}
function summary(H,P){const {Q,g}=cyc(H,P),{C,labels}=sccFixed(g);let large=0,nC=0,hot=0,sizes=[];for(const [j,c] of C.entries()){
 const e=c.flatMap(v=>g.get(v).filter(([w])=>labels.get(w)===j));if(e.length){nC++;large=Math.max(large,c.length);if(e.some(z=>z[1])){hot++;sizes.push(c.length);}}
 }return [H,Q,g.size,nC,large,hot,sizes.sort((a,b)=>b-a).slice(0,8)];}

function UB(L,H0,omit=[]){const small=2*L+32;let best=0n,wh=[];
 for(let H=H0;H<=small;H+=3){if(omit.includes(H)) continue;const {Q,g}=cyc(H,[3,5]);let D=new Map([...g.keys()].map(id=>[id,1n]));for(let i=0;i<L;i++){const E=new Map;for(const [k,es] of g)E.set(k,es.reduce((s,[v])=>s+D.get(v),0n));D=E;}
 for(const [k,c] of D)if(c>=best){if(c>best){best=c;wh=[];}wh.push([H,Math.floor(k/Q),k%Q]);}}
 return {L,B:String(best),H0,which:wh.slice(0,15),maxima:wh.length,root:Math.exp(Math.log(Number(best))/L)};}
function charHot(H,lo,hi){const {Q,g}=cyc(H,[3,5]),{C,labels}=sccFixed(g);const c=C.sort((a,b)=>b.length-a.length)[0]; const ind=new Map(c.map((v,i)=>[v,i])),A=c.map(k=>g.get(k).filter(([v])=>ind.has(v)).map(([v])=>ind.get(v)));
const n=c.length;let B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));const f=[1n];for(let k=1;k<=n;k++){const D=A.map(row=>Array.from({length:n},(_,j)=>row.reduce((s,i)=>s+B[i][j],0n)));const tr=D.reduce((s,a,i)=>s+a[i],0n);if(tr%BigInt(k))throw "char";const ck=-tr/BigInt(k);f.push(ck);for(let i=0;i<n;i++)D[i][i]+=ck;B=D;}
let M= new Map(c.map(v=>[v,1n]));const iterate=()=>new Map(c.map(v=>[v,M.get(v)+g.get(v).filter(([x])=>M.has(x)).reduce((s,[x])=>s+M.get(x),0n)]));for(let i=0;i<128;i++)M=iterate();const D=iterate();let lower=Infinity,upper=0;for(const v of c){const x=Number(D.get(v))/Number(M.get(v))-1;lower=Math.min(x,lower);upper=Math.max(x,upper);}if([...c].some(v=>D.get(v)*1000n<=BigInt(lo+1000)*M.get(v)))throw "lower";if([...c].some(v=>D.get(v)*1000n>=BigInt(hi+1000)*M.get(v)))throw "upper";
return {H,n,coeff:f.map(String),l:lower,u:upper,gate:c.filter(v=>Math.floor(v/Q)===0&&g.get(v).length===2).map(v=>[v,g.get(v)])};}

const b=UB(48,7),c=UB(160,7,[13]);
if(b.B!=="662479100"||BigInt(b.B)*100n**48n>=153n**48n)throw Error("large-caps upper");
if(c.B!=="12918589060028300804743358560"||BigInt(c.B)*2n**160n>=3n**160n)throw Error("runner-up upper");
const a4=charHot(4,1536,1537),a13=charHot(13,1500,1501);
if(a4.n!==17||a13.n!==46||!a4.gate.length||!a13.gate.length)throw Error("recurrent gate");
if(a4.coeff.join(",")!=="1,0,0,0,-3,-4,-3,0,0,6,7,2,0,0,-1,-2,0,0")throw Error("characteristic");
console.log(b,c,a4,a13);
```
