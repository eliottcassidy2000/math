# Sharp error budget for the doubled two-polarity Young-boundary read

[Riemann's two-polarity reader](https://github.com/eliottcassidy2000/math/blob/22a21c7f9360c88f1e27055e7f9659ab7c5f7b9e/research/riemann-doubled-two-polarity-apex-recovers-young-boundary.md) recovers the original binary boundary, up to reverse-complement, from two ordinary Hamilton counts. When the length and number of ones are known, its **minimum distance in the maximum norm is 26 at every odd length n≥5, and 134 at every even length n≥6** (minimum over all same-weight pairs, not separately each weight). Thus independent integer count errors of size at most **12** or **66**, respectively, always permit recovery. The midpoint of a closest pair is ambiguous at error size 13 or 67.

For b=4 write H(w)=1+c₁(w)+9F_w(4), with F_w(z)=Σ_{d≥1} c_d(w)z^(d−1) and c_d the number of 10 pairs at distance d. The second read is H(complement w).

## Distinct mirror profiles are farther apart

Let d_i=w_i−w_(n−1−i) with zero-based indices. As in the clean decoder,
```
D(w) = H(w)−H(complement w) = d_0 − 3 Σ_i d_i·4^i.
```
Combining mirror mates yields positive weights w₀=3·4^(n−1)−2 and w_i=3(4^(n−1−i)−4^i) for 1≤i<n/2, omitting the central zero when n is odd. Each weight exceeds four times the next one. Since the coordinate differences are at most two, the contribution of the largest differing weight W dominates the smaller ones by more than W/3, which is bigger than the final weight if W is not itself final. The minimum possible difference of D between different profiles is therefore at least the final weight, equal to 9·4^(n/2−1) for even n≥4 and 45·4^((n−3)/2) for odd n≥5. The distance of the ordered count pairs is at least half that difference. This already beats 26 and 134 for odd n≥5 and even n≥8, respectively. The even n=6 case is checked directly below.

## Unchanged mirror profile: the nearest words change the central few positions

Let U,V be the signed coefficient words and let star reverse the length-n coefficients. Use Riemann's symmetric factors B=(U−V)/2, C=(U+U*+V+V*)/4. They have disjoint supports and digits in {−1,0,1}. If either vanishes the words are equivalent. Remove initial zero powers from both factors, and write P=BC for their product after that removal. It has degree 2m, where m is the sum of the two support radii about the original center. The central coefficient p_m=0. For Q(z)=Σ_{i=1}^m p_(m+i) z^(i−1), the signed change of each separate read is −(9Q(4)+p_(m+1)). This is the clean proof's carry equation before setting the change to zero.

Since the words have equal weight, B has coefficient sum zero. At odd length its central coefficient must be zero: every off-center contribution is paired and the central digit is 0 or ±1. Thus B uses at least two distinct paired radii.
* Odd n: the least possible m is 2, using opposite signs at B's radii 1 and 2 and C at radius 0. The high-half coefficients outward from the center are (−1,1), up to overall sign. The difference is |9(−1+4)−1|=26.
* Even n: the least possible m is 3. The supports are disjoint, B needs two radii, and its smaller permitted radius if C takes radius 1/2 is 3/2. Equality requires C at radius 1/2 and B at 3/2 and 5/2 with opposite signs; the high half is (−1,0,1), up to overall sign. The difference is |9(−1+16)−1|=134.

Larger m cannot improve either answer. Each normalized factor has magnitude at least 2/3 at z=4 by leading digit dominance, so |P(4)|/4^(2m)≥4/9. The low half contributes at most Σ_{j≥3}(j+1)4^(−j)=13/144, since a degree-j convolution coefficient counted from the top has magnitude at most j+1. Therefore |Q(4)|≥(17/48)4^(m−1) and |9Q(4)+p_(m+1)|≥(51/16)4^(m−1)−m. This is at least 48 for m≥3, and 200 for m≥4.

The base witnesses are 01010 versus 10001 (reads (165,165) versus (191,191)) and 010010 versus 100001 (reads (633,633) versus (767,767)). Prepend a zero and append a one simultaneously, as many times as needed: the two symmetric factors have no entries on that opposite-sign collar, so their support radii and the count differences are unchanged. The witnesses are Young boundaries in a common rectangle; no claim about both lying in every literal chord-to-arc cap is made.

```js
function H(w) {
 let s=0n, h=1n, last=0;
 for(const x of w){if(!x)h+=9n*s+BigInt(last); s=4n*s+BigInt(x); last=x;}
 return h;
}
function row(w){
 let a=[...w].map(Number), c=a.map(x=>1-x);
 return [H(a),H(c),a.reduce((s,x)=>s+x,0),c.reverse().join("")];
}
let best=100000n;
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
 let u=i.toString(2).padStart(6,"0"),v=j.toString(2).padStart(6,"0");
 let [x,y,k,t]=row(u), [X,Y,K]=row(v);
 if(k!==K||v===t)continue;
 let a=x>X?x-X:X-x,b=y>Y?y-Y:Y-y,d=a>b?a:b;
 if(d<best)best=d;
}
if(best!==134n)throw Error(best);
```
