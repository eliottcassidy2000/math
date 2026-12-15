# A critical 248-gap upper bound from 173 source residues

One of the [critical upper bounds for the bidirectional early guard](https://github.com/eliottcassidy2000/math/blob/a9bad258f325a7045d59aa9fbd6c3569fa4b7ef7/research/weil_gilbreath_248_guard_bidirectional_steps_eight_exact_marks.md) is the depth-172 height at ending offset +11 ≤56. The real value is 56; raising only that height to 60 breaks two guard cells. Here is a raw arithmetic certificate of the **bound**, without any folded-height or comparison-sign inputs. It uses a smaller footprint than the [mod-56 whole-strip certificate](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md).

The needed raw interval is precisely offsets −161…+11, with the same prime-248 anchor at offset 0. Keep four labels at −161, −1, 0, +11:
```
191909777   191912783   191913031   191913203
```
Keep the ordered residues of the 173 raw labels modulo **40**, enforce strict increase and reject multiples of **3 and 7**. Modulo 40 already excludes even and 5-divisible labels. No other primality test is made on the alternative positions. There are exactly **1,920** admissible integer lifts (1,920 left and one right, relative to the fixed 248 gap). Their final heights are

| Depth-172 height at +11 | 0 | 16 | 20 | 56 |
| --- | ---: | ---: | ---: | ---: |
| Lifts | 384 | 384 | 384 | 768 |

Thus the supplied residue-and-span information proves the required upper bound on the actual consecutive-prime row, even though it does **not** recover that height exactly. With mod **32** and exclusion of multiples of **3,5,7,11,13**, the 4,320 lifts do recover it exactly (all 56). These are two different budgets; neither is claimed optimal.

A numerical increase in the residue modulus does not ensure that the bound survives. With modulus **46** and exclusions through 19, move only the labels at −52 and −31 by −46 and +46 respectively. They become 191911777 and 191912309. All four anchors, the order, and the residue word survive, and no candidate is divisible by a checked prime. The resulting height is **60**. These synthetic lifts are not claimed to be consecutive-prime windows.

## Exact enumeration

Within each of the two marked pieces, take the least positive successive increments with the prescribed residue differences. The resulting minimal labels are r_i. Every other lift is r_i+M k_i with nondecreasing k_i; the endpoints fix k_0 and k_n. A backward cumulative table prunes only states that cannot reach the exact endpoint after the wheel exclusions. Enumerate those coordinates, take the full shared-source absolute differences, and record the one final height.

~~~js
const a=191904000,b=191919001,S=new Uint8Array(b-a+1),small=[];
for(let p=2;p*p<=b;p++)if(!small.some(q=>p%q===0)){
 small.push(p);
 for(let x=Math.max(p*p,Math.ceil(a/p)*p);x<=b;x+=p)S[x-a]=1;
}
const p=[];for(let x=a;x<=b;x++)if(!S[x-a])p.push(x);
const k=p.indexOf(191913031),X=p.slice(k-161,k+12);
if([X[0],X[160],X[161],X[172]].join()!=='191909777,191912783,191913031,191913203')
 throw Error('anchors');
function lifts(x,m,Q){
 const r=[x[0]],n=x.length-1;
 for(let i=1;i<=n;i++)r.push(r[i-1]+1+(x[i]-x[i-1]-1)%m);
 const t=(x[n]-r[n])/m,B=Array.from({length:n+1},()=>Array(t+1).fill(false));
 B[n][t]=true;
 for(let i=n-1;i>=0;i--){let z=false;for(let j=t;j>=0;j--){
  z=z||B[i+1][j];B[i][j]=z&&Q.every(q=>(r[i]+m*j)%q!==0);
 }}
 function* gen(A=[x[0]],k=0){
  const i=A.length;if(i===n+1){yield A.slice();return;}
  for(let j=k;j<=t;j++)if(B[i][j]){A.push(r[i]+m*j);yield* gen(A,j);A.pop();}
 }
 return [...gen()];
}
function apex(x){
 x=x.slice();for(let n=x.length-1;n;n--)for(let j=0;j<n;j++)x[j]=Math.abs(x[j]-x[j+1]);
 return x[0];
}
for(const [m,Q,counts,expected] of [
 [40,[3,7],[1920,1],{0:384,16:384,20:384,56:768}],
 [32,[3,5,7,11,13],[1440,3],{56:4320}]
]){
 const L=lifts(X.slice(0,161),m,Q),R=lifts(X.slice(161),m,Q),h={};
 for(const l of L)for(const r of R){const z=apex(l.concat(r));h[z]=(h[z]??0)+1;}
 if([L.length,R.length].join()!==counts.join()||JSON.stringify(h)!==JSON.stringify(expected))throw Error(m);
}
const Y=X.slice();Y[161-52]-=46;Y[161-31]+=46;
if(Y.some((x,i)=>(x-X[i])%46!==0||(i&&x<=Y[i-1])||
   [2,3,5,7,11,13,17,19].some(q=>x%q===0))||apex(Y)!==60)throw Error('phantom');
~~~

This certifies one marked bound in one actual prime cone. It does not derive the other guard supplies, a uniform residue criterion, or a bound at the infinite wall anchored at prime 2.
