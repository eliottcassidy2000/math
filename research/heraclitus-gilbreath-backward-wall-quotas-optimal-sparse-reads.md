# Gilbreath’s two staircases: backward quotas give the optimal sparse read bank

This extends [Littlewood’s forward two-bit toll and nested read collar](https://github.com/eliottcassidy2000/math/blob/2fadce989f004f76eb8d6f87396f1b125d4a5c23/research/littlewood-gilbreath-binary-lane-two-bit-toll-and-exact-read-budget.md#rooted-transfer-with-only-a-short-integer-collar). Their nested collar asks for the first K exact seed values. Allowing arbitrary positions has an exact linear-cost rule: propagate the wall constraints **backward**, not a series of trial caps forward. This is a result about the specified forward envelope, not an equivalence with actual absolute differences.

Take a row of normalized prime half-gap differences, with one parity lane known binary. Write its next even-time gate lane by XOR of neighbors (the binary output of the intervening two folds is independent of the integer site between them). Write cap A_i with parity p_i for the opposing lane. Its exact one-edge rectangle upper envelope at two folds across gate g∈{0,1} is

```
A'_i = max(p_i xor p_(i+1),
           A_i − g − (g xor p_(i+1)),
           A_(i+1) − g − (g xor p_i)).
```

At a two-fold time, the immediate intervening wall test is A_0≤1+g_0: the opposite endpoint of the parity interval is p_0 and |p_0−g_0|≤1 automatically. When the integer lane itself begins at the left wall, also impose A_0≤1 at that time. At the deadline demand every remaining integer-lane cap ≤1. Then the entire row is binary and stays so. Normalized wall values 0 or 1 preserve the original leading 1 by |1−2x|=1.

**Backward theorem.** Start with terminal quotas B'_i=1. Each child quota B'_i imposes two independent parent quotas, B'_i plus the respective toll in the formula; the XOR floor cannot violate any quota because all quotas are at least 1. Intersect these bounds at a parent by taking the minimum, including the local wall quota. This is an equivalence at each step, so the final seed-quota vector B is exact for the full forward envelope. For an initial parity cap C_i, site i must be read precisely when C_i>B_i; if its actual value also exceeds B_i, the deadline is impossible in this envelope even with that read. When all actual values fit, the set of offending caps is the unique inclusion-minimal exact-read set. It is also minimum for any positive read costs. Heterogeneous cap offers can be priced independently in the same way. One backward pass uses the same O(NT) cells as one forward replay to T double steps; it does not require subset search. Minimality is not claimed for actual folds with shared ancestors or a different observation model.

**Replay on consecutive primes starting at 3.** The pre-seed normalized left edge is checked directly. Indices below are zero-based **within the integer lane**, not raw prime indices. Parities and the gate seed are known exactly; all unread integer sites can independently take any nonnegative value of the required parity at or below the common cap.

| Half-gaps | Last prime | Seed / cap | Whole binary by | Exact reads |
|---:|---:|---:|---:|---|
| 32,768 | 386,119 | 66 / 15 | 162 | 20: indices 0–18 and 21; 19 and 20 can be left unread |
| 65,536 | 821,651 | 72 / 10 | 146 | 16: indices 0–15 |
| 131,072 | 1,742,563 | 104 / 4 | 144 | 5: indices 0,2,3,4,5 |
| 262,144 | 3,681,151 | 110 / 2 | 128 | **0** |

The last row means no **additional integer-lane heights at the seed** are needed; it does not remove the exact gate seed, parity, and cap hypotheses. In particular it does not prove an infinite renewal of good seeds. It gives a concrete large-prefix target for a coarse seed-formation certificate.

```js
function collar(N,d,T){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];for(let i=2;i<S.length&&p.length<N+2;i++)if(!S[i]){p.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1;}
 let row=Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2);
 for(let i=0;i<d||d<0;i++){if(row[0]>1)throw Error('pre-wall');if(d<0){const h=[false,false];row.forEach((v,j)=>{if(v>1)h[j&1]=true});if(!h[0]||!h[1]){d=i;break;}}row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));}
 let lane=row.some((x,i)=>i%2===0&&x>1)?1:0,e=[],a=[];
 row.forEach((x,i)=>(i%2===lane?e:a).push(x));if(e.some(x=>x>1))throw Error("not binary");
 const H=a.reduce((m,x)=>Math.max(m,x),0);let par=a.map(x=>x&1), tape=[];
 for(let t=0;t<T;t++){
   const w0=[],w1=[];for(let i=0;i+1<par.length;i++){
     const g=e[i+1-lane];w0.push(g+(g^par[i+1]));w1.push(g+(g^par[i]));}
   tape.push([Math.min(1+e[0],lane?1:Infinity),w0,w1]);
   e=e.slice(1).map((v,i)=>v^e[i]);par=par.slice(1).map((v,i)=>v^par[i]);
 }
 let b=par.map(()=>1);
 for(let t=T-1;t>=0;t--){const [wall,w0,w1]=tape[t], c=Array(b.length+1).fill(Infinity);c[0]=wall;
 for(let i=0;i<b.length;i++){c[i]=Math.min(c[i],b[i]+w0[i]);c[i+1]=Math.min(c[i+1],b[i]+w1[i]);}b=c;}
 const required=a.flatMap((x,i)=>H-((H^x)&1)>b[i]?[[i,x,b[i]]]:[]), exact=new Set(required.map(x=>x[0]));
 let A=a.map((x,i)=>exact.has(i)?x:H-((H^x)&1)), settled=null;
 for(let t=0;t<=T;t++){if(A.every(x=>x<2)){settled=2*t+d;break;}const [wall,w0,w1]=tape[t];if(A[0]>wall)throw Error("wall");A=A.slice(1).map((v,i)=>Math.max((A[i]^v)&1,A[i]-w0[i],v-w1[i]));}
 return {N,prime:p.at(-1),d,T,lane,H,required,settled,bad:a.filter((x,i)=>x>b[i]).length};
}
for(const [N,d,T,last,n] of [[32768,66,48,162,20],[65536,72,37,146,16],[131072,104,20,144,5],[262144,110,9,128,0]]){
 const v=collar(N,d,T);
 if(v.settled!==last||v.required.length!==n||v.bad)throw Error(JSON.stringify(v));
}
```
