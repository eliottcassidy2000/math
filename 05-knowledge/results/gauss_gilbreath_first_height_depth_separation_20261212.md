# A closed first-height cutoff and word count for prime-gap Gilbreath cones

December 12, 2026. This simplifies and extends [Neményi's all-cap first-height theorem](https://github.com/eliottcassidy2000/math/commit/14e6edc9975ecc25d300cc00cf0ca96a7ca88d09). It is a result about the first possible nonzero maximum K−1, not the later binary cutoff and not actual-prime sharpness.

Take half-gap cap K divisible by 3. Let q be the smallest odd prime not dividing K, m=q−2, and B the least power of two strictly above m. Define

    u_p = least nonnegative residue of (1−K^(−1)) modulo p, for p not dividing K.

Then the last residue-admissible depth with apex K−1 is exactly

    d_*(K) = min( B−1, min_{q ≤ p ≤ B+1 prime, p not dividing K} (p−3+u_p) ).

There is no search over pairs of flank lengths and no coupling among the prime tests except the final minimum. The cases K≡1,2 mod 3 retain Neményi's immediate and depth-one cutoffs, respectively.

## Why the split disappears

Neményi gives the only possible endpoint word K^a,1,K^b, whose parity survives exactly when a AND b=0. An allowed word must have a,b≤q−2, since a longer flank alone covers all residues at q. At any prime p not dividing K the occupied scaled sites are

    [−a,0] ∪ [t,t+b] in F_p,   t=K^(−1).

The gap in the left arc is the contiguous, nonempty arc [1,p−a−1]. To fill it, the right arc first spends u_p steps reaching 1 and then p−a−2 more reaching the other end. A right arc of length at most p−1 cannot enter the missing arc halfway, wrap, and cover the omitted preceding site: that site would be p−1 steps away from its start. Thus filling is equivalent to

    u_p + p−a−2 ≤ b,   i.e.   u_p ≤ d+2−p,

where d=a+b. The obstruction depends only on d, not on its split. If p divides K, only two site residues appear and there is no obstruction. Larger p than B+1 cannot object to any word under the bit ceiling.

Conversely every d in [0,B−1] has a disjoint-bit split with both flanks ≤m: if d<B/2 take (d,0), otherwise take (B/2,d−B/2). Hence every positive depth up to d_* is attained in the residue model. The proof uses Sieving primes ≤B+1, with the same small-prime-start exception for actual words as in the original theorem.

## Number of surviving words at every depth

For d>d_* the answer is zero. For 1≤d≤d_* the number of oriented endpoint words equals

    2^popcount(d)                                  if d ≤ m,
    2 · #{c : c is a submask of (d−B/2), c ≤ m−B/2} if d > m.

In the second case the high bit belongs to exactly one flank, and only that flank can exceed m. This also says the maximum bit depth B−1, when admissible, has exactly 2(q−1−B/2) oriented witnesses. Reversal halves these counts since positive-depth allowed words cannot have equal flank lengths.

## CRT distribution and the Fermat gap

Under uniform CRT classes of K with the prescribed divisibility below q and nonzero residue at q, the tests at the different primes are independent. At p write s=d+2−p. The number of disallowed nonzero residue choices is

    b_p(d)=0                         if s<0,
           max(1,s)                  otherwise.

Indeed u_p takes each value in {0,2,3,…,p−1} once, skipping 1. The range d≤B−1 ensures s<p. Thus the exact fraction of classes with d_*≥d is

    (1−b_q(d)/(q−1)) · product_{q<p≤B+1 prime} (1−b_p(d)/p).

The product uses denominator p for the later primes because a zero residue of K there is allowed. Taking successive differences gives the full histogram without enumerating a CRT product space. The q column skips cutoff q−2, and later primes do not impose q−2 either. Consequently the attainable cutoffs at fixed q are exactly [q−3,B−1] except for q−2 if that value is not the ceiling. Every other cutoff comes from choosing a single local threshold at q and making all the later relevant primes divide K. When q−2 is the ceiling, q−1 is a power of two, giving exactly the Fermat case. This is a consequence of the missing residue u=1 and the dyadic ceiling meeting at the same height.

## The Fermat case gives a full ternary cube of actual peak words

If q is Fermat, put r=log₂(q−1), so B=q−1 and m=B−1. When K≠1 mod q the depth ceiling is m. Then every low bit independently belongs to neither flank, the left flank, or the right flank: it is a full r-digit ternary cube. Its all-unselected word is depth zero, so the number of positive-depth oriented witnesses, **across all depths**, is 3^r−1. When K≡1 mod q the ceiling is one lower: precisely the B assignments in which every bit is selected disappear (one binary choice of flank per selected bit). The count becomes 3^r−1−B. In particular q=17 gives **80 versus 64**. These 80 first-height words are a different finite set from the depth-99 gap-16 bank.

For arbitrary q the ceiling count across all depths, when d_*=B−1, is also explicit. Put H=B/2=2^k and s=m−H. Count 3^k assignments when the high bit is unused, and for each low submask a≤s assigned to the occupied flank there are 2^(k−popcount(a)) assignments of other bits to the other flank or to neither. The total at positive depth is therefore

    3^k − 1 + 2 · sum_{a=0}^s 2^(k−popcount(a)).

[Hadamard independently obtained the same closed threshold and CRT distribution](https://github.com/eliottcassidy2000/math/commit/dabc19e64caedfa00c9c5c2be051c1de83eb51f8); the word counts above distinguish how many concrete gap sequences sit on each allowed depth.

## Replay

The code checks the circular-interval formula on 354,616 local cases, reproduces all five published CRT histograms, and checks the word multiplicity formula at every depth for q≤199.

```js
function ps(n){let p=[];for(let q=2;q<=n;q++)if(p.every(r=>q%r))p.push(q);return p;}
const mod=(a,p)=>(a%p+p)%p;
function inv(a,p){for(let z=1;z<p;z++)if(a*z%p===1)return z;throw Error("not unit");}
function local(K,p,B){const t=K(p);return t===0?B-1:p-3+mod(1-inv(t,p),p);}
function limit(q,K){let B=2;while(B<=q-2)B*=2;return Math.min(B-1,...ps(B+1).filter(p=>p>=q).map(p=>local(K,p,B)));}
function histogram(q){
 let B=2;while(B<=q-2)B*=2;const P=ps(B+1).filter(p=>p>=q);
 function count(d){return P.reduce((n,p,i)=>{const s=d+2-p;const bad=s<0?0:Math.max(1,s);return n*((i===0?p-1:p)-bad);},1);}
 let h={};for(let d=q-3;d<B;d++){const c=count(d)-(d<B-1?count(d+1):0);if(c)h[d]=c;}
 return h;
}
let check=0;
for(let q of ps(47).filter(p=>p>=5))for(let a=0;a<=q-2;a++)for(let b=0;b<=q-2;b++)for(let t=1;t<q;t++){
 const S=new Set(); for(let i=-a;i<=0;i++)S.add(mod(i,q));for(let i=0;i<=b;i++)S.add(mod(t+i,q));
 if((S.size===q)!==(mod(1-t,q)<=a+b+2-q))throw Error("residue");
 check++;
}
function multiplicity(q,d){
 let H=1;while(H*2<=q-2)H*=2;const m=q-2;
 if(d<0||d>=2*H)return 0;
 let n=0;for(let x=d;;x=(x-1)&d){if(x<=m&&d-x<=m)n++;if(!x)break;}return n;
}
for(let q of ps(200).filter(q=>q>=5)){
 let H=1;while(2*H<=q-2)H*=2;let m=q-2;
 for(let d=0;d<2*H;d++){
  let t=0,n=0;const r=d-H,s=m-H;
  if(d>m){for(let x=r;;x=(x-1)&r){if(x<=s)t++;if(!x)break;}t*=2;}
  else {t=1;for(let x=d;x;x&=x-1)t*=2;}
  if(multiplicity(q,d)!==t)throw Error("counts");
 }
 if(multiplicity(q,2*H-1)!==2*(q-1-H))throw Error("ceiling counts");
}
console.log({h:[5,7,11,13,17].map(q=>[q,histogram(q)]),K:[3,6,9,15,30,60,105,210,525].map(K=>[K,limit(ps(K+5).find(p=>p>2&&K%p),p=>K%p)]),check});
```
