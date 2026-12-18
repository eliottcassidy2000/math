# Independent reflection switches multiply the bounded-fold register count

The [eventual polynomial theorem](https://github.com/eliottcassidy2000/math/blob/f58b362e34da3fa1efeee552cdc095f34803a71b/research/gilbreath-cap-limited-fold-register-all-length-census.md) counts terminal/maximum/last-address tables of length-n words over gates 0,…,c. [Cauchy’s short scaffold](https://github.com/eliottcassidy2000/math/blob/7440baef9233054d5f0495e82a857c08055ba3ce/research/gilbreath-cap-register-degree-sharp-every-cap.md) proved its degree is c+1. Here the coefficient has an exponential lower bound: writing `k=floor(c/2)`, for c≥3 and n≥8k,
```
N_c(n) ≥ 2^k binom(n−8k+c+1,c+1).
```
Equivalently the eventual leading coefficient in the binomial basis of degree c+1 is at least 2^k. This does not assert the coefficient is sharp. The construction is longer than Cauchy’s single scaffold; it builds many disjoint orders of labeled addresses.

## Two choices at every layer

Put h=c−1 and start with h,h. The entering c begins at its unique last maximum (time zero) and the prefix puts it below c. Every other input x returns to itself and has already visited `M_x=max(x,h−x)`. No later gate exceeds h.

At the start of a layer let the active inputs and their current values be the same interval [a,b], with a+b=h; all already assigned trajectories lie in that same interval but have earlier, larger marked maxima. If b−a≥3, put g=b−1 and use
```
g,g, h, g,g, h .
```
The first pair of folds fixes every input below b and sends b to b−2, so b’s last visit to its own maximum b is at the start of the layer. The first h-fold sends a to b, giving a’s last visit; the next g-pair sends this b to b−2. The last h-fold sends that value to a+2 and restores all the still-active inputs to themselves. Every trajectory now lies in [a+1,b−1]. No later layer rises to b.

For an active interior input x, the intermediate values are bounded by M_x: the two paired-fold interior values are respectively `b−1−x≤h−x` and `b−1−(h−x)=x−a−1≤x`. So the only relevant new maxima are the stated last visits. Earlier assigned trajectories cannot exceed b during the layer, strictly less than their own marked maxima. Conjugating the entire layer by the h-fold (add h before and after it) reverses the order of the two last visits, keeps the same smaller live interval and leaves each interior input at itself. Thus the binary choice is independent at every layer.

## End at the center

When two consecutive values a,a+1 remain, finish with gates a,a+1,1. Their last maxima occur in high-then-low order, at the start and the second gate, and neither terminal equals its maximum. When three consecutive values a,a+1,a+2 remain, finish with a,a+2,a+1,a+1,1. Their last maxima occur high, low, middle; the last gate again leaves each strictly below its maximum. In the a=0 three-site case the first zero gate moves the high address one place, without changing that order. One initial h-fold before either ending exchanges its low and high input labels and causes no later visit to an already retired maximum. Earlier retired states are confined to the same central interval and have strictly higher maxima, including the original c.

There are k−1 outer layers and one terminal choice. Their two options produce 2^k distinct orders of last-address labels. Each word has length at most 2+8(k−1)+6=8k and can be padded at the end to that length. Its c+1 last-address positions and its final position give c+2 independent zero-padding slots. The c+1 ordered addresses recover the cumulative padding in all the marked slots; the known length recovers the remaining final padding. Distinct orders cannot be identified by padding. This proves the bound.

This concerns bounded integer carry words, not a cap for prime gaps, and not the leading coefficient of a prime-window count.

## Replay

```js
function make(c,flip){
 const h=c-1,w=[h,h];let a=0,b=h,i=0;
 while(b-a>=3){
   const g=b-1,s=flip(i++);if(s)w.push(h);
   w.push(g,g,h,g,g,h);if(s)w.push(h);
   a++;b--;
 }
 if(flip(i))w.push(h);
 if(b-a===1)w.push(a,a+1,1);
 else w.push(a,a+2,a+1,a+1,1);
 return w;
}
function table(c,w){
 const s=Array.from({length:c+1},(_,i)=>[i,i,0]);
 w.forEach((g,j)=>s.forEach(r=>{r[0]=Math.abs(r[0]-g);if(r[0]>=r[1]){r[1]=r[0];r[2]=j+1;}}));
 return s;
}
for(let c=3;c<=20;c++){
 const seen=new Set();
 for(let m=0;m<(1<<Math.floor(c/2));m++){
   const w=make(c,i=>(m>>i)&1),T=table(c,w), marks=T.map(x=>x[2]);
   if(new Set(marks).size!==c+1||Math.max(...marks)>=w.length)throw Error([c,m,w,T]);
   const order=marks.map((x,j)=>[x,j]).sort((a,b)=>a[0]-b[0]).map(q=>q[1]).join();
   if(seen.has(order))throw Error([c,m,order]);seen.add(order);
 }
}

```
