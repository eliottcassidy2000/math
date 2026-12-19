# The first collisions in the near-maximum Ferrers window

[Shannon's localization](https://github.com/eliottcassidy2000/math/blob/21f05c0e2df5e33e8513f3493321f30d58108ef6/research/chan-pak-common-tail-ferrers-defect-local-formula.md#conversely-a-bounded-score-deficit-is-localized-at-the-seam) reduces bounded normalized losses in the common-tail family to finitely many seam words. It does **not** make the seam uniquely readable from its score. Here are the first collisions and the difference between two kinds of information loss.

## A uniform four-site certificate

Let o,z be the numbers of ones and zeros, m=min(o,z), and Δ the full Hamilton-count loss from the sorted word. Work in the band Δ/2^m≤225/16 and let m grow. If s ones remain after the first zero, Shannon's lower bound is (2^s−1)(2^(z−1)−1)−1. For s≥5 this is already larger than (225/16)2^m once m≥5, since after normalization it is at least 31/2−32/2^m. Apply the same argument to the reversed complement to control the zeros before the last one. Thus the seam is among the 70 eight-bit words with four ones and four zeros. This certifies coverage of the band, not merely a search over selected shapes.

Up to reversing and complementing the full picture take δ=o−z≥0. Write a=b+δ, and w₀=11110000. With the binary marks of Shannon's local formula, define A=W(w₀)−W(w), B=V(w₀)−V(w), and define C to be its entire residual constant after subtracting A+B. Then

    Δ = (2^δ A+B) 2^b + C,
    m = b+4.

With finitely many candidates, at sufficiently large m a true collision in the band requires equality of the coefficient 2^δ A+B and of C. Any leading coefficient greater than 225 is also eventually excluded. For δ≥5 the only candidate in the band is the sorted word: every nonsorted word has A≥8, and already 32·8>225. The finite check only needs δ=0,…,4. For δ=0 we identify reversed complements; for δ>0 the opposite imbalance belongs to the opposite composition.

## Balanced: a limiting triple splits at exact precision

For δ=0 the first repeated normalized limiting gap is **225/16**, with the three inequivalent seam words 00111100, 01011010 and 01100110. Their exact losses are

    225·2^b−46,   225·2^b−60,   225·2^b−62,

respectively. Thus two of the distinct defects remain just two full paths apart as the surrounding blocks grow. There are no actual collisions through this limiting level in the balanced band, modulo reversal-complement.

## One extra marked vertex: a true two-shape collision

For δ=1 the two seam words **10111000** and **11010100** have different end marks (A,B)=(14,56) and (28,28), but both have C=−8. With any b≥1 they have the identical full count, at loss 84·2^b−8. The normalized leading loss is **21/4**, and this is the first true collision in the band among all fixed imbalances; at δ=2 the one leading tie splits at exact precision, and δ≥3 has no leading tie in the band. The two words define distinct marked-hub structures: deleting the hub leaves a transitive order with only one allowed identification. This is a statement about marked common-tail structures, not tournament isomorphism with the hub forgotten or Chan–Pak coverage.

## Exhaustive local replay

```js
const W=w=>[...w].reduce((a,b,i)=>a+(+b?0:2**i),0);
const rev=w=>[...w].reverse().map(c=>1-+c).join("");
function H(w){let p=0,e=0,h=1;for(let c of w){let b=+c;if(!b)h+=p+e;p=2*p+b;e=b;}return h;}
const s="11110000",R=[];
for(let i=0;i<256;i++){
 const w=i.toString(2).padStart(8,"0");if(w.replaceAll("0","").length!==4)continue;
 const A=W(s)-W(w),B=parseInt(s,2)-i,C=H(s)-H(w)-(w[0]==="0")-(w.at(-1)==="1")-A-B;
 if(w!==s&&A<8)throw Error("minimum left mark");
 R.push([w,A,B,C]);
}
const out=[];
for(let delta=0;delta<=4;delta++){
 const groups=new Map(),full=new Map();
 for(const [w,A,B,C] of R){
  if(delta===0&&w>rev(w))continue;
  const l=2**delta*A+B;if(l>225)continue;
  if(!groups.has(l))groups.set(l,[]);groups.get(l).push([w,C]);
  const key=l+":"+C;if(!full.has(key))full.set(key,[]);full.get(key).push(w);
 }
 out.push([delta,[...groups].filter(([,r])=>r.length>1),[...full].filter(([,r])=>r.length>1)]);
}
if(JSON.stringify(out.map(([d,s,e])=>[d,s.map(x=>x[0]).sort((a,b)=>a-b),e.map(x=>x[0])]))!==JSON.stringify([[0,[225],[]],[1,[84,150,186,210],["84:-8"]],[2,[180],[]],[3,[],[]],[4,[],[]]]))throw Error("collisions");
console.log(out);
```
