# Exact feedback cost for a center versus a sunflower of rivals

The [two-rival result](https://github.com/eliottcassidy2000/math/blob/add54c75c7f6fc5643f43787a1ccfb4b72ab668f/research/gilbreath-centered-two-rival-false-flags-closed-form.md) describes the six-read Gilbreath flag profile. Its proof extends to any number m≥1 of rivals when their difference sets from the center form a sunflower: s common coordinates (the core), and m pairwise disjoint private sets (the petals). Only distinguish the center from the set of rivals, not one rival from another. Physical binary coordinates may not be reread. With t adversarial wrong answers, write L=2t+1. Feasibility means every petal has at least max(0,L−s) coordinates. In that case the exact optimum is
```
fixed      L + (m−1) max(0,L−s);
adaptive   L + (m−1) min(t+1, max(0,L−s)).
```
Thus when s<t the feedback saving scales exactly as (m−1)(t−s). For example three disjoint petals with two lies cost 15 fixed versus 11 adaptive reads. The result is for the observer model, not a claim that every four-class profile has sunflower conflict geometry.

## Proof

Complement coordinates to make the center zero. For a fixed bank the projected distance to each rival must be at least L, giving feasibility and the fixed optimum; failure of feasibility even on the full physical menu rules out adaptation as well.

If s≥L read just L core coordinates. Otherwise query all s core coordinates first, stopping early if the answer is already determined. Let u ones and z zeroes remain in the transcript. The center has budget h=t−u, and any rival j=t−z. A petal has at least h+j+1=L−s coordinates. Process the first m−1 petals in order, skipping excluded rivals. While processing a petal, a zero spends one lie for its own rival and a one spends one lie for the center and every other rival. A nonfinal petal needs at most j+1 zeroes, and if the center survives, at most I ones are spent in total before the last petal. For the last pair, center and last rival both already paid those I lies. Therefore the remaining cost is at most h+j+1−2I, or zero if already determined. The total private cost is at most h+m(j+1). This also bounds a branch that first excludes the center earlier: by then at most h+1 ones and at most m(j+1)−1 zeroes have been seen. Including the core, the cost is at most L+(m−1)(t+1) (subtracting (m−1)z only improves it). Choose the better of this and the fixed bank.

For the lower bound when s<L, answer one on the first t core queries and zero elsewhere, until either those t core ones have been delivered or m−1 rivals have been excluded. The center is still possible. If the t core ones come first (including a tie), continue with zeros. All m rivals must eventually be excluded. Since the only ones seen were t at core coordinates, excluding any specified rival requires at least L total reads in its difference set. This costs at least the fixed bound, because at most s reads can serve as shared core reads.

Otherwise fewer than t core ones arrived by the time m−1 rivals were excluded. No shared zero was read. Therefore excluding each of those rivals required at least t+1 zeroes on its own petal. These petals are disjoint and none of those queries distinguishes the remaining rival from the center. If c core ones have already been read, answer one on the next t−c reads distinguishing the remaining rival from the center, and then zero on that difference set. Elsewhere answer zero. Both words remain possible until at least L total queries in their difference set. Counting the (m−1)(t+1) previously spent private queries yields the second bound. Taking the minimum of the two branches proves the optimum. The same pair argument handles s≥L. The construction treats coincident truth columns as separate physical read slots, not as permission to reread a single coordinate.

The exact decision replay below checks asymmetric petal capacities, including infeasible cases. The Gilbreath calculation supplies the two-petal starting example; [Ferrers exchange cuts](https://github.com/eliottcassidy2000/absolute-shtuka/commit/42240c06dad25887a2a71b418da57defa59b5c05) distinguish a shared carrier from its separate copies, and the [one-use factor-bank count](https://github.com/eliottcassidy2000/math/commit/1fa43cdd748d2f5a295408cc233eef000e8a9161) explains why the physical coordinate stock is part of the theorem.

```js
function exact(s,P,t){
 const group=[s,...P],L=2*t+1;
 if(P.some(x=>x+s<L))return Infinity;
 const memo=new Map();
 function go(A,h){
  if(h[0]<0||h.slice(1).every(x=>x<0))return 0;
  const k=A.join()+'/'+h.join();if(memo.has(k))return memo.get(k);
  let r=Infinity;
  for(let i=0;i<A.length;i++)if(A[i]){
   const B=A.slice();B[i]--;
   const u=h.map((v,j)=>Math.max(-1,v-Number(j>0&&(i===0||i===j))));
   const v=h.map((v,j)=>Math.max(-1,v-Number(!(j>0&&(i===0||i===j)))));
   r=Math.min(r,1+Math.max(go(B,u),go(B,v)));
  }
  memo.set(k,r);return r;
 }
 return go(group,Array(P.length+1).fill(t));
}
let cases=0;
for(let m=1;m<=4;m++)for(let t=0;t<=2;t++)for(let s=0;s<=2*t+2;s++){
 const L=2*t+1,F=L+(m-1)*Math.max(0,L-s), A=Math.min(F,L+(m-1)*(t+1));
 const p=Array(m).fill(0);
 function go(i){
  if(i===m){if(exact(s,p,t)!==(p.every(x=>s+x>=L)?A:Infinity))throw Error([m,t,s,p]);cases++;return;}
  for(let j=Math.max(0,L-s-1);j<=Math.max(0,L-s)+1;j++){p[i]=j;go(i+1);}
 }go(0);
}
if(cases<500)throw Error('insufficient replay');
```
