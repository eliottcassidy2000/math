# Feedback with bad-characteristic fields: sharp first case and a general lower bound

[Euclid's mixed-characteristic bank](https://github.com/eliottcassidy2000/math/blob/e2634c097800f97b9e88bc7e5023a4642853eb26/research/euclid-abelian-tensor-noisy-field-bank-allowing-bad-characteristic.md) leaves the adaptive case open. In its exceptional orders N divisible by 16 and by the square of an odd base-2 Wieferich prime, an adaptive protocol needs at least
```
2t + floor(t/2) + 2 + s
```
field reads with t wrong whole reports and s announced erasures. The bound is sharp for t=0,1: one lie costs **4+s** reads, versus ceil(3(3+s)/2) fixed. Outside the exceptional orders, Euclid's universal field gives the sharp adaptive budget 2t+s+1 whenever at least two laws are possible (otherwise zero). The general exceptional upper bound is 3t+2+s by using his no-erasure fixed bank, retrying erased reports with a fresh field of the same observational type. These are query counts over arbitrarily large fields, not bit or wire prices.

## Honest prefix followed by a balanced fork

Start with Euclid's central law and three specific neighbors, which differ from it only in dyadic torsion row 1, dyadic row 2, and the marked odd-prime row 1 respectively. Each answer can separate the center from at most two neighbors. Erase the first s queries, and give honest central answers for k=floor((3t+2)/2) nonerased queries. No algorithm can stop during this prefix: the least covered neighbor is distinguished by at most floor(2k/3)≤t answers. At the end, choose that neighbor. Let c≤floor(2k/3) be its coverage. Keep answering as the center on distinguishing queries until t center answers have been given, then respond as the neighbor for t distinguishing queries; all other queries have the same reply in both worlds. Until the pair sees 2t+1 distinguishing queries both worlds are feasible. Already k−c wasted nonerased queries lie outside the pair, and k−c≥floor(t/2)+1. This proves the claimed adaptive lower bound without assuming the protocol uses only the three canonical field types.

## Four queries for one lie

Use the three canonical types from Euclid's theorem. Divide the necessary torsion rows into blocks X,Y,Z as follows: X is dyadic row 1, Y is dyadic row 2, Z is the family of odd-primary rows not seen by the selected characteristic-two fields. Every remaining necessary row is either common to all types, or can be put into Z if it is missing from those characteristic-two fields. The two odd types supply (X,Z) and (Y,Z), the characteristic-two type supplies (X,Y). In every successful answer project to the indicated rows and also extract the common rows; proofs of these projections are in the original field criterion. Common rows are recovered by majority across at least three effective queries. They can equivalently be appended to every block.

Ask (X,Z) and (Y,Z) first. If the two Z reports disagree, the lie is spent, so one fresh query of each odd type returns the entire truth. If they agree, Z is correct. Now ask (X,Y) twice. If the two pair replies agree they are correct. If they disagree, one uses the sole lie, so the first two reports were honest and give the correct X,Y. This works for arbitrary block alphabets and even when not every block combination corresponds to a law. Erasures just add one query each using distinct fields of the appropriate type.

## Finite guide, not a general upper bound

On the idealized binary cube of three independently variable blocks, exact transcript recursion reaches the lower bound for t≤5 and s≤3, including when the targets are restricted to a center and its three neighbors in the no-erasure check. Extending the upper strategy to larger t and arbitrary block alphabets is still open here.

```js
function solve(e,s,T){
const V=T??[0,1,2,3,4,5,6,7],masks=[3,5,6],B=masks.map(M=>[...new Set(V.map(v=>v&M))].map(r=>V.map(v=>(v&M)===r?0:1)));
const cache=new Map();
function ok(v,d,s){if(v.filter(x=>x<=e).length<=1)return true;if(!d)return false;const k=[d,s,...v].join();if(cache.has(k))return cache.get(k);
let ans=B.some(q=>q.every(w=>ok(v.map((x,j)=>Math.min(e+1,x+w[j])),d-1,s))&&(!s||ok(v,d-1,s-1)));cache.set(k,ans);return ans;
}
let d=0;while(!ok(V.map(()=>0),d,s))d++;return [d,cache.size]
}
for(let t=0;t<=5;t++)for(let s=0;s<=3;s++)
 if(solve(t,s)[0]!==2*t+Math.floor(t/2)+2+s)throw Error("binary budget");
```
