# Exact cooling test and the highest missed input for an odd Gilbreath wall

The [cap-14 wall transfer](https://github.com/eliottcassidy2000/math/blob/0add310729fbf744ce4db8cd522a7a61bc05f847/research/prime-run-cap-fourteen-exact-left-boundary-cooling-budget.md) gives a sufficient low-tail budget; the [cap-10 catalogue](https://github.com/eliottcassidy2000/abstract-structures/blob/310b24c0d8cb95634cb5879bb90802349ecf7a80/concepts/guarded-computation/gilbreath-gap-ten-73-start-height-and-odd-wall-transfer.md) verifies the complete maps by checking individual inputs. Here the exact test takes just one backwards scan and works for *arbitrary* nonnegative even controls, without any eventual small-control hypothesis.

Let c=(c₁,…,cₙ), S=Σcᵢ, and F be the successive updates h←|h−cᵢ| on positive odd h. Write Tᵢ=Σ_{j>i}cⱼ. Then:

1. F(h)=max(1,h−S) for all h iff **cᵢ≤Tᵢ+2 for every i**.
2. When this fails, let i be the **rightmost** violation. The highest odd h≤S+1 which does not cool to 1 is **S−2Tᵢ−3**. Its output is exactly 3.
3. Set D=max(0,maxᵢ(cᵢ−Tᵢ−2)). The shortest repair by appending controls in {0,2} uses exactly D/2 twos. The summary (S,D) composes under concatenation by
   (S_A,D_A) · (S_B,D_B) = (S_A+S_B, max(D_B,D_A−S_B)).
   This composition computes exact algebraic repair requirements; physically adjoining prime blocks does not automatically concatenate their left-edge controls.

## Proof

At h≥S+1 all updates subtract, so no test above S+1 is needed. Work backwards, starting with the empty suffix, for which the set of inputs giving 1 is {1}. Suppose the suffix mass is T and prepend an even c. The largest input under consideration is now c+T+1. If the suffix cools every odd input up to T+1, prepending c loses precisely the odd inputs below c−T−1 (and loses none when c≤T+2). The highest lost input, when there is one, is c−T−3 and folds to T+3; the suffix then subtracts down to 3.

If the suffix already has a hole, let its largest hole be H>0. On the positive branch h>c the largest hole becomes c+H. On the other branch every input is less than c, so none can replace c+H as the largest. Consequently a rightmost violation with suffix mass Tᵢ creates the largest hole cᵢ−Tᵢ−3, and prepending the earlier controls carries the hole upward by their total mass and preserves its output 3. This proves 1 and 2. Appending a bank of twos adds precisely its total mass to every earlier Tᵢ and introduces no violation. The displayed composition follows by applying the same tail-mass shift to all indices in A and none in B.

For example, the genuine consecutive primes 23,29,31 give a tail [6,2] and control word [6,4]. Its mass is 10 but its highest missed input is 7, which exits at 3. One extra abstract control 2 repairs the entire map. Thus bounded gaps alone do not guarantee a cooling map, even on a genuine prime block. Also, if all controls are at most B, once the backwards scan has accumulated B−2 it can stop looking for violations earlier in the word. Initial low controls or a large *total* mass are not substitutes for appropriately placed suffix mass.

This is an exact staged interface for the parity-marked Young boundary, not a leading-wall proof: it does not establish that actual prime controls always have D=0, that arbitrary extra 2s can be inserted into the genuine triangle, or that local prime blocks can be placed at the required rank and depth.

## Independent exhaustive check (JS)

```js
let checks=0;
for(let len=0;len<=6;len++){
 function visit(c){
  if(c.length<len){for(let a=0;a<=10;a+=2)visit([...c,a]);return;}
  let S=0,T=-1,D=0;
  for(let i=c.length-1;i>=0;i--){
   D=Math.max(D,c[i]-S-2);
   if(T<0&&c[i]>S+2)T=S;
   S+=c[i];
  }
  let last=0,lastOutput=0;
  for(let h=1;h<=S+3;h+=2){
   const r=c.reduce((z,x)=>Math.abs(z-x),h);
   if(h<=S+1&&r!==1){last=h;lastOutput=r;}
   if(h>S+1&&r!==h-S)throw Error('tail');
  }
  if(last!==(T<0?0:S-2*T-3)||(last&&lastOutput!==3))throw Error('hole');
  for(let k=Math.max(0,D/2-1);k<=D/2;k++){
   const t=[...c,...Array(k).fill(2)],total=S+2*k;
   let good=true;
   for(let h=1;h<=total+1;h+=2)
    if(t.reduce((z,x)=>Math.abs(z-x),h)!==1){good=false;break;}
   if(good!==(k===D/2))throw Error('repair');
  }
  checks++;
 }
 visit([]);
}
if(checks!==55987)throw Error(checks);
```
