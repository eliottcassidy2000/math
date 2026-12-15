# Two named wheel checks replace the marked gap bit on the actual 248 fixture

Work in [Weil's raw-span model](https://github.com/eliottcassidy2000/math/blob/9c603590e57680eef0aa015554c3537077b2a9d9/research/weil_gilbreath_248_guard_from_raw_span_one_gap_bit.md): ordered residues mod 56 on source offsets −242 through +120, only the two outer labels exact, strict increase, and the mod-three and mod-five exclusions. Do not supply the magnitude bit for the 248 gap or either of its two adjacent comparison signs.

**Add just two raw wheel checks**: the source label at −1 is not divisible by 11, and the label at 0 is not divisible by 29. Of the 1,216 integer lifts, exactly 800 survive. Every survivor passes the whole guard and satisfies the seven original upper bounds (56,24,6,6,8,6,6), in the order (+11,+43,+96,+97,+104,+106,+107) at depth 172. In contrast to requiring the incoming gap to exceed 24, the new checks allow **320 gap-24 lifts**.

The arithmetic mechanism is local. As in Weil's computation, all 64 failures without the extra checks have marked gap 24. The possible shifts of the two source endpoints relative to the actual record, their frequencies within that gap-24 fiber, and the failures are:
```
 shifts         lifts   failures
 (0,−224)        320      32      191912807 at 0 is divisible by 29
 (56,−168)       320       0      retained
 (224,0)          96      32      191913007 at −1 is divisible by 11
```
The same two exclusions also pass all actual labels in the packet, as required.

**Minimality for divisibility checks.** The two single-label modifications (0,−224) and (224,0), with every other source label actual, each fail the guard. They move disjoint individual labels, so any guarantee using only named divisibility exclusions needs at least two slots, and the only sufficient pair of slots at size two is {−1,0}. The first altered number factors as 29·331·19993, so no extra full wheel whose primes are all below 29 can see that failing lift. Since 11 and 29 suffice, 29 is the exact largest-prime threshold for this restricted wheel extension. This is neither a lower bound on arbitrary observations nor a uniform prime-height bound.

## Replay

```js
function verify(){
function lift(A,M,Q,fixed=[],signprefix=0,G=null){
 const n=A.length-1,R=[A[0]],S=A.slice(2).map((x,i)=>Math.sign(x-2*A[i+1]+A[i]));
 for(let i=1;i<=n;i++) R.push(R.at(-1)+1+(A[i]-A[i-1]-1)%M);
 const K=(A[n]-R[n])/M,C=Array.from({length:n+1},()=>Array(K+1).fill(false));
 const ok=(i,x)=>Q.every(q=>x%q)&&(!fixed.includes(i-242)||x===A[i]);
 C[n][K]=true;
 for(let i=n-1;i>=0;i--)for(let k=K,s=false;k>=0;k--){s=s||C[i+1][k];C[i][k]=s&&ok(i,R[i]+M*k);}
 const T=[A[0]],out=[];
 function rec(i,k){if(i>n){out.push(T.slice());return;}
  for(let b=k;b<=K;b++)if(C[i][b]){
   const x=R[i]+M*b;
   if(i===242 && G!==null && (typeof G==='function'?!G(x-T.at(-1)):x-T.at(-1)!==G))continue;
   if((signprefix===1 || Array.isArray(signprefix)&&signprefix.includes(i-242)) && i>=2 && Math.sign(x-2*T[i-1]+T[i-2])!==S[i-2])continue;
   T.push(x);rec(i+1,b);T.pop();
  }
 }rec(1,0);return out;
}

const p=[];for(let x=191903031;x<=191918031;x+=2){
 let q=3;while(q*q<=x&&x%q)q+=2;if(q*q>x)p.push(x);
}
const k=p.indexOf(191913031), A=p.slice(k-242,k+121);
const assert=x=>{if(!x)throw Error("replay failure")};
assert(A.length===363 && A[241]===191912783);

const ls=lift(A,56,[3,5]),fold=x=>x.slice(1).map((v,j)=>Math.abs(v-x[j])),cut=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
function fail(B){let r=B;for(let t=0;t<172;t++)r=fold(r);for(let d=0;d<=63;d++){
 for(let j=-69+d;j<=120;j++)if(d>=cut(j)&&d<=Math.max(cut(j),cut(j-1))&&r[j+70-d]>4)return true;r=fold(r);}return false;}

const S=ls.filter(B=>B[241]%11&&B[242]%29),F=[11,43,96,97,104,106,107],U=F.map(()=>0),bad=S.filter(fail);
let gaps=new Map();
for(const B of S){let r=B;for(let t=0;t<172;t++)r=fold(r);
 F.forEach((j,i)=>U[i]=Math.max(U[i],r[j+70]));
 const g=B[242]-B[241];gaps.set(g,(gaps.get(g)||0)+1);
}
return {surviving:S.length,bad:bad.length,ceilings:U,gaps:[...gaps]};

}
const z=verify();if(z.surviving!==800||z.bad||z.ceilings.join()!=="56,24,6,6,8,6,6"||!z.gaps.some(([g,n])=>g===24&&n===320))throw Error(z);
console.log(z);
```
