# An arbitrary single negative gate has full fourth-bit mixed rank

The [all-boundary theorem](https://github.com/eliottcassidy2000/math/blob/8045233a0c242ab81b2498073ce0dcf1bcceb687/research/gilbreath-all-boundary-signs-full-mixed-quotient.md) treats a single sign at position zero. In fact **one negative sign anywhere**, including a strictly interior position, leaves full mixed rank P−3 at every dyadic width P≥8. Moreover for P≥16 one can choose a basis in which **every earlier mask has exactly two sources**, even when a [lower-digit single edit is forced to cover half the board](https://github.com/eliottcassidy2000/math/blob/7510eeabd9b43883be627de7cdf5263032a4d53d/research/gilbreath-one-before-blind-seam-unique-half-width-gate.md). At P=8 two references require a larger earlier mask, namely (5,0) and (5,2); for both the two-source span has rank 4 rather than 5.

For the [paired read formula](https://github.com/eliottcassidy2000/math/blob/466f5d90d032003507723f71bfffce717dd5b4b5/research/gilbreath-paired-invisible-edits-full-fourth-bit-span.md), earlier invisible gate g=(u,i) and later invisible gate h=(w,k) return the earlier mask when i−k is a submask of w−u and the later gate is active. For reference (v,j), activity of h is its unsigned one-carry indicator XOR the Lucas path test k−j ⊆ v−w, provided w<v and the reference has odd unsigned downstream count. The latter requires v&j=0; if not, the reference acts as all-positive for this experiment.

## Parity lifts

Lift both earlier and later gates by (u,i)→(2u,2i+e) with the same e. The carry count, parity of unsigned downstream count, and Lucas bridge are unchanged. Write the sole live reference as (v,j).
* If v is even, only the copy e=j mod 2 feels it, as reference (v/2,floor(j/2)); the other copy is positive.
* If v is odd, j is even because v&j=0. Both copies see reference (floor(v/2),j/2). The extra low comparison bit is permitted by the odd difference. At equality of the smaller reference and later gate heights the additional Lucas possibility requires that the smaller gate coincide with the live reference, which is not invisible.

Thus induction supplies the even masks on each of the smaller interior blocks {2,4,…,P−4} and {3,5,…,P−3}. A two-source earlier mask stays two-source.

## Three universal seams

For g=(1,1), both (3,1) and (5,1) are bridged later candidates. Their unsigned counts are P−4 and P−6≡2 mod 4, so the former is inactive unsigned and the latter active unsigned. If the reference switches off (5,1), then j=0 or 1, v>5, and the same Lucas condition also switches on (3,1): the difference in height tests is just two and only the low bit can be tested here. This gives {1,2}. Reflection gives {P−3,P−2} with the same later heights.

For g=(1,3) use (2,2) or (2,3). Both are unsigned active and bridged. If both are switched off, j≤2, v>2, and the consecutive integers 2−j,3−j are both submasks of v−2. When j=0 or 1 this forces v≡1 mod 4. When j=2 it forces v odd, and v&j=0 again gives v≡1 mod 4. If v≥9, the bridged gate (6,2) is unsigned inactive but gets activated: its Lucas difference 2−j uses only low bits of v−6≡3 mod 4. If v=5, use (10,2), which is unsigned active and cannot be switched by that earlier reference. All witnesses exist at P≥16; in particular binom(P−7,2) has valuation two and binom(P−11,2) has valuation one. This gives {3,4}. The three seams join the two smaller blocks and attach sites 1 and P−2.

At P=8 the replay checks all 27 live choices and finds mixed rank 5. At P=16 all 81 choices already span with two-source earlier masks alone. Induct from 8 for unrestricted mixed masks and from 16 for the two-source claim. The resulting basis can be a tree of P−3 earlier edges. The replay also checks all 243 live choices at P=32. This is a linear span of mixed experiments at a fixed reference; it is not a reachability claim for a single prime tape.

## Exact replay

```js
function atlas(P,vc,jc){let pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};const act=[];
for(let u=2;u<P-1;u++)for(let i=1;i<P-1-u;i++){const n=P-1-u,k=pc(i)+pc(n-i)-pc(n),z=i-jc,a=vc-u;const f=a>0&&z>=0&&(z&a)===z;
if(k>0&&((k===1)!==f))act.push([u,i]);}
function options(u,i){return act.filter(([v,j])=>v>u&&i>=j&&(((i-j)&(v-u))===i-j));}
return options;}
for(const P of [8,16,32]){
 let all=0,onlyEdges=0,exceptions=[];
 for(let v=0;v<P;v++)for(let j=0;j<P-v;j++){
  if(v&j)continue;
  const W=atlas(P,v,j);
  function rank(edgesOnly){
   const B=Array(P).fill(0n);let r=0;
   for(let u=1;u<P-1;u++)for(let i=1;i<P-1-u;i++){
    if(!(u&i)||(edgesOnly&&(u&(u-1)))||!W(u,i).length)continue;
    let x=0n;for(let s=u;;s=(s-1)&u){x|=1n<<BigInt(i+s);if(!s)break;}
    while(x){const k=x.toString(2).length-1;if(B[k])x^=B[k];else{B[k]=x;r++;break;}}
   }
   return r;
  }
  if(rank(false)!==P-3)throw Error("rank");
  all++;
  const r=rank(true);if(r===P-3)onlyEdges++;else exceptions.push([v,j,r]);
 }
 if(all!==(P===8?27:P===16?81:243))throw Error("count");
 if(P===8?JSON.stringify(exceptions)!=="[[5,0,4],[5,2,4]]":exceptions.length!==0)throw Error("edges");
 console.log(P,all,onlyEdges,exceptions);
}
```
