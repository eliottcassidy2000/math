# The second bit of a dyadic Gilbreath wall is one marked orientation parity

Use the full difference array on a strictly increasing integer tape beginning at 2, with every later label odd. The left wall is the actual odd-valued wall, not the binary-valued half-gap wall starting at 3. Write U(t,j) for the absolute-difference array and W_t=U(t,0). At the comparison that constructs W_(t+1), put c_t=1 if U(t,0)>U(t,1), and c_t=0 otherwise. There is never a tie there because the parities are opposite. The first comparison has c_0=0. For every dyadic depth D≥2,

```
W_D ≡ p_D + 2(c_0+...+c_(D−1))  (mod 4).
```

Thus fixing the endpoint mod four leaves exactly one orientation-parity **aggregate** to retain at the marked address. That aggregate determines whether the odd apex is 1 or 3 modulo four. It is not a claim that a single arbitrary interior comparison suffices, nor a bound on the apex height.

**Proof.** At all off-wall columns after the first fold, entries are even. Consequently any off-wall difference compares two even values, and taking its absolute value leaves the result unchanged modulo 4. This also holds on the off-wall part of the first comparison, between odd labels. The signed forward shift Δ is therefore valid modulo four except at the wall. For an odd difference, changing its sign adds 2 modulo four, so every wall reversal injects +2 in column zero. A column-zero injection propagated by later signed differences contributes its own value up to sign at a future wall, and ±2 agree modulo four. Thus the wall is the signed binomial apex plus 2 times the number of those injections.

At D=2^r≥2 all interior binomial coefficients are divisible by four except the middle one, which is 2 modulo four. Indeed v₂(binomial(D,j))=r−v₂(j), since binomial(D−1,j−1) is odd. The original labels contribute p_0+p_D+2p_(D/2)≡p_D, since p_0=2 and p_(D/2) is odd. This gives the formula and shows why Rule 90's endpoints alone cannot supply the second bit. For a fixed endpoint and a cached marked history before the last comparison, only the last orientation needs updating; the aggregate must not be confused with a fresh local read made without that history.

## Smallest prime-valued dyadic alias with a fixed endpoint

For D=8, the following two **prime-valued but nonconsecutive** tapes have identical residues mod four at every labeled input position, the same final endpoint 29, and both have seven initial wall ones:
```
2,3,5,7,11,13,17,23,29   ->  W_8=1
2,3,5,7,11,13,17,19,29   ->  W_8=3.
```
They differ only at one interior address, by four. Hence all their off-wall values agree modulo four at every depth, not just at the input. Their last wall comparisons use right neighbors 0 and 4 against left value 1. The last orientation differs, so the orientation aggregate separates them correctly. In the 1 tape the prime 19 is skipped; in the 3 tape the prime 23 is skipped. This is not a counterexample on actual consecutive primes.

It is the first possible dyadic depth with this fixed-endpoint, earlier-wall-one alias on prime-valued tapes beginning at 2. At depth two the first wall-one condition forces p_1=3 and the endpoint specifies the tape. At depth four the previous wall-one conditions force p_1,p_2,p_3=3,5,7: at depth three the alternative to p_3=7 is 9, not prime. Again the endpoint specifies the tape. At depth eight the only admissible smallest endpoint below 29 with enough prime sites is 23, which forces the actual initial prime block. Thus 29 is also the smallest right endpoint at that depth.

## Why that bit is not a height certificate

Replace 29 above by 31 in both tapes. Now the apices are 1 and 5, with the same top residues mod four at every address and the same **entire** wall orientation word. All earlier left-wall values are still 1. If the promised choices really are 1 versus 3, the bit suffices. If the promise is absent, 1 versus 5 already needs more height information. In this pair the last incoming even heights are 2 and 6.

The archive separates [affine wall sign fibers](https://github.com/eliottcassidy2000/math/blob/8dda9c4459a18777ad9e6c487c7ba9c1602c8660/research/gilbreath_unconditional_odd_wall_affine_cone_and_rank_gate_20261215.md) from exact wall height, [translated prime-wheel tapes](https://github.com/eliottcassidy2000/math/blob/8dda9c4459a18777ad9e6c487c7ba9c1602c8660/research/gilbreath-orientation-hostile.md) from the exact consecutive prefix, and [dyadic named addresses](https://github.com/eliottcassidy2000/math/blob/8dda9c4459a18777ad9e6c487c7ba9c1602c8660/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-DYADIC-WALL.md) from genuine integer heights. The mod-four bit is a precise second layer, not a proof of Gilbreath.

## Replay

```js
const q=()=>{
const primes=[];for(let i=2;i<=107;i++)if(primes.every(p=>i%p))primes.push(i);
function trace(a){let x=a.slice(),w=[],c=[],s=[];while(x.length>1){s.push(x[1]);c.push(+(x[1]<x[0]));x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));w.push(x[0]);}return {w,c,s};}
function search(D){let found=null;
for(const end of primes.filter(p=>p>=primes[D])){
 const groups=new Map(),address={};
 function rec(a,j){
  if(found)return;
  if(a.length===D){const b=[...a,end],t=trace(b),h=t.w.at(-1);
   if((h!==1&&h!==3)||!t.w.slice(0,-1).every(x=>x===1))return;
   const k=b.map(x=>x%4).join(""),q=groups.get(k)??{};q[h]??=[b,t];groups.set(k,q);
   if(q[1]&&q[3])found=[end,k,q];return;
  }
  for(;j<primes.length&&primes[j]<end;j++){const next=[...a,primes[j]];if(trace(next).w.at(-1)===1)rec(next,j+1);}
 }
 rec([2],1);if(found)return found;
}
return found;}
return [search(4),search(8)];
};
const a=q();
if(a[0]!==null||a[1][0]!==29||a[1][2][1][1].w.at(-1)!==1||a[1][2][3][1].w.at(-1)!==3)throw "depth-8 sample";
function fold(t){const w=[],c=[];while(t.length>1){c.push(+(t[1]<t[0]));t=t.slice(1).map((x,i)=>Math.abs(x-t[i]));w.push(t[0]);}return [w,c];}
const [A,B]=[23,19].map(j=>fold([2,3,5,7,11,13,17,j,31]));
if(String(A[0])!=="1,1,1,1,1,1,1,1"||String(B[0])!=="1,1,1,1,1,1,1,5"||String(A[1])!==String(B[1]))throw "height-5 sample";
```
