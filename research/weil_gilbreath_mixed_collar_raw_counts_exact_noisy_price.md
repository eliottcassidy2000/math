# Raw interval sums cost exactly ceil(5D/2) on the mixed-collar panel

On the [35 named windows around the 248-gap collar](https://github.com/eliottcassidy2000/math/blob/dcd01cc7718fb2dec12e9d450302b5466cb6835e/research/weil_gilbreath_248_collar_four_cut_shared_count_certificate.md), the complete joint cap verdict consists of two nonconstant bits S and M. The former breaches exactly at the all-zero three-switch word, and M breaches iff b=0 when c=0 or a=0 when c=1. The three switches a,b,c are at ending-rank offsets 44,48,50 from prime 191,913,031 at depth 172. The intervening switch u=46 does not affect any verdict but can affect a raw contiguous count. This is the locality distinction in [Dedekind's nearby wider panel](https://github.com/eliottcassidy2000/math/blob/6dcb7ac51191764a2042f1d86fd9ffa57ca5b9ef/research/gilbreath-248-gap-moving-cut-exact-two-counts.md).

If e integer answers may be wrong and s erased, put D=2e+s+1. The **exact fixed raw contiguous-sum price** for this joint report is **ceil(5D/2)**, allowing repeats. Thus the clean cost is 3, one erasure costs 5 and one wrong reply costs 8. Only two marked *subset* counts are needed cleanly; even **adaptive** contiguous counts need three cleanly.

## Four switches give the complete lower bound

Pin every other height to its actual value. The surviving independent switches are ordered (a,u,b,c), with actual heights (0,0,4,4). Divide the changes of raw counts by four and subtract known constants. Each interval now reads one contiguous subset of changes (+a,+u,−b,−c), or sees none. Encode a switch assignment by a+2u+4b+8c and use the same 1,2,4,8 encoding for a query's support. The following pairs have different joint outputs:
```
pair of assignments   query supports whose replies differ
14,15                  1  3  7 15
13,14                  1  2  6 14
 1, 7                  3  2  4 12
 6,10                  7  6  4  8
 6,14                 15 14 12  8
```
Every listed pair needs D differing responses. Each contiguous support occurs exactly twice in the right column, so N reads can cover at most 2N of the 5D obligations. Pinning all other switches only weakens the problem. This is a certificate on five particular collisions, not an asymptotic counting argument.

## Banks attaining the price

The supports (15,6,12) have distance at least one for the joint verdict. The supports (7,15,2,14,4) have distance at least two: checking the 16 assignments directly suffices. Each support is a literal closed interval between its extreme selected offsets. There are no other variable sites between 44 and 50, so these banks work on the full panel, not just in the pinned test. For even D repeat the five-read bank D/2 times. For odd D use (D−1)/2 copies and the three-read bank once.

For the clean adaptive lower bound, any first interval projects onto one of the ten nonempty supports or none. The following is one possible first reply (normalized by subtracting the reference count and dividing by four) for each support on which no single second interval determines the joint output:
```
support     1  3  7 15  2  6 14  4 12  8
reply       0  0  0  0  0  0  0  0 −1  0
```
This also gives a self-contained finite proof without needing the larger prime replay. The prior [noise cost via unsafe subspaces](https://github.com/eliottcassidy2000/abstract-structures/blob/23814e0d7dac0fe4c1b88c6a191bf1c7571f37fa/abstract-concepts/unsafe-subspace-sharp-noisy-certificate.md) exploits permitted linear mixing; here contiguity instead makes each query cover two explicit collision obligations. The inputs are independently capped synthetic alternatives to one prime-derived row, not alternative consecutive-prime data.

```js
const I=[1,3,7,15,2,6,14,4,12,8];
const v=(mask,x)=>[1,1,-1,-1].reduce((s,c,i)=>s+c*(mask>>i&1)*(x>>i&1),0);
function report(x){const j=(x&1)|((x>>1)&6);return String(+(j===0))+"11001010"[j];}
const A=Array.from({length:16},(_,i)=>i);
const collide=(bank,S=A)=>S.some(x=>S.some(y=>report(x)!==report(y)&&bank.every(i=>v(i,x)===v(i,y))));
const first=[0,0,0,0,0,0,0,0,-1,0];
for(let j=0;j<I.length;j++)
 if(!I.every(k=>collide([k],A.filter(x=>v(I[j],x)===first[j]))))throw Error(j);
for(const [D,bank] of [[1,[15,6,12]],[2,[7,15,2,14,4]]])
 for(const x of A)for(const y of A)if(report(x)!==report(y)&&bank.filter(i=>v(i,x)!==v(i,y)).length<D)
  throw Error([D,x,y]);
```
