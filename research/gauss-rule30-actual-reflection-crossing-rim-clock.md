# Rule 30's actual reflected orbit crosses on a positive density of rows

[Shannon's one-update reflection-pair transport](https://github.com/eliottcassidy2000/math/blob/c442345cda54aaca0983014c12dc05923ded1d2d/research/wolfram-all-reflection-pairs-stochastic-transport.md) orders two outputs when both rules see the **same** row. Here we iterate each rule on the singleton. Those two full orbits are mirror images, but the one-update stochastic order does not persist. In fact their cumulative population profiles cross on a set of rows of lower density at least **2979/4096** (47,664 of 65,536 phases).

Let L_j(t),R_j(t) be the two rim bits at distance j inward, starting from the moving extreme sites −t,+t. Set negative indices to zero. The local rule is l XOR (c OR r), hence

    L_j(t+1)=L_(j−2)(t) XOR (L_(j−1)(t) OR L_j(t))
    R_j(t+1)=R_j(t) XOR (R_(j−1)(t) OR R_(j−2)(t)).

The initial values are both the singleton. The difference between the original and reflected left cumulatives after j sites is the sum of L_i−R_i for i<j. Thus if two of these sums have opposite signs, neither orbit row is stochastically to the left of the other. This test survives arbitrary missing information about the center: the two finite rim registers evolve without an interior input.

A small symbolic witness: the first five rim pairs are periodic from t=2 with period eight. At t≡1 mod 8 (t≥9) the length-three difference is −1 and the length-five difference is +1. The first actual crossing is t=9; direct iteration of rows 0 through 8 finds none. Also, the two orbits are never identical after t=1: at even t≥2 the length-two difference is +1, and at odd t≥3 the length-three difference is −1. These two statements require only the three-bit recurrence, not a random model.

For the stronger density, the width-40 rim state repeats exactly from time 50 with period 65,536. Exactly 47,664 of those phases include both signs, giving the lower bound from the finite deterministic cycle. Another 3,923 show only negative signs and 13,949 only positive signs within the observed radius; their farther cuts are unclassified. This is an actual fixed-impulse statement, but it concerns the moving rims rather than the stationary center. It says nothing yet about any Rule 30 prize.

Three archive lenses: [the center-versus-moment seam ledger](https://github.com/eliottcassidy2000/math/blob/e5c7226306234773b0975ea9b2bf2dab961464bc/research/littlewood-rule30-public-impulse-moment-and-seam-ledger.md) motivated keeping cut-by-cut counts; [the signed Collatz rails](https://github.com/eliottcassidy2000/math/commit/5f69ab0) motivated evolving the two sides separately before comparing phases; [the exact Gilbreath paired cuts](https://github.com/eliottcassidy2000/math/blob/8e234d047217987c3c9daccef867d2063c750f67/research/gauss-gilbreath-cut204-three-suffix-routes.md) motivated insisting that opposite signs occur on the same row.

## Node replay

~~~js

function clock(w,lim=200000){
 let a=1n,b=1n; const seen=new Map(),rows=[],W=BigInt(w),mask=(1n<<W)-1n;
 for(let t=0;t<lim;t++){
 const key=(a<<W)|b;
 if(seen.has(key)){const start=seen.get(key),per=t-start,z=rows.slice(start);return {w,start,per,both:z.filter(r=>r===3).length,others:[0,1,2].map(y=>z.filter(r=>r===y).length)};}
 seen.set(key,t);let s=0,k=0,A=a,B=b;
 for(let i=0;i<w;i++){s+=Number(A&1n)-Number(B&1n);if(s<0)k|=1;if(s>0)k|=2;if(k===3)break;A>>=1n;B>>=1n;}rows.push(k);
 const aa=((a<<2n)^((a<<1n)|a))&mask,bb=(b^((b<<1n)|(b<<2n)))&mask;a=aa;b=bb;
 }return {w,cap:lim};
}

const expected=[[5,2,8,1],[32,34,4096,2786],[40,50,65536,47664]];
for(const [w,s,p,c] of expected){const x=clock(w);if(x.start!==s||x.per!==p||x.both!==c)throw Error(JSON.stringify(x));}
let row=[1], first=0;
for(let t=0;t<=17;t++){
 let d=0,lo=0,hi=0;
 for(let i=0;i<row.length;i++){d+=row[i]-row[row.length-1-i];lo=Math.min(lo,d);hi=Math.max(hi,d);}
 if(lo<0&&hi>0&&!first)first=t;
 const q=[0,0,...row,0,0];row=Array.from({length:row.length+2},(_,i)=>q[i]^(q[i+1]|q[i+2]));
}
if(first!==9)throw Error("first crossing");
console.log({expected,first});
~~~
