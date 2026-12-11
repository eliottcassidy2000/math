# An exact arithmetic-progression sieve for missing #699 columns

The [joint residue rails](https://github.com/eliottcassidy2000/math/commit/528f6ed4fb5664f6f586e950a7aa064c4f1cfdc0) bound the differences of two columns. Keeping h consecutive points of an arithmetic progression improves the polynomial degree by almost h−1, and gives an exact CRT count for any prescribed step in the necessary relaxation.

Fix an Erdős #699 row n, first index i, and prime cutoff y≥2i. Use all prime powers q=p^e exactly dividing n−a with p>y and 0≤a<i. The q's are pairwise coprime: any shared prime would divide the difference of two distinct offsets of size <i. Let Q be their product. Call a column missing if i<j≤n/2 and binom(n,i), binom(n,j) have no common prime >y. This is the stronger witness cutoff, not a failure of the original conjecture.

## Exact interval geometry on a prime-power rail

A missing column must satisfy j mod q in [0,a] on every rail from offset a. Indeed p divides binom(n,i). Apply

    (n)_(a+1) binom(n−a−1,j−a−1) = (j)_(a+1) binom(n,j).

The whole q must divide (j)_(a+1), and p>i means only one factor there can be divisible by p.

Now require h≥2 columns j,j+d,...,j+(h−1)d all to pass these residue tests. On a rail q, let δ be the least signed representative of d mod q. The **exact** number of starting residues mod q that pass is

    max(0, a+1−(h−1)|δ|).

To prove it, note that successive differences between representatives in [0,a] are in [−a,a]. Because q>2a they must be identical as integers, not just congruent. Therefore the representatives form an integer progression of step δ, and its two endpoints give the formula. Taking the product over rails counts the exact number of start classes modulo Q in the necessary CRT relaxation. Each class then contributes its exact integer interval count after imposing i<j≤floor(n/2)−(h−1)d. Passing the relaxation does not imply a genuine missing column; higher carry digits can still supply a witness.

In particular put B=floor((i−1)/(h−1)). Every all-missing progression obeys

    Q | d ∏_(1≤b≤B)(d²−b²),
    ∏_(0≤a<min(i,h−1)) rough_y(n−a) | d,

where rough_y keeps all prime powers of primes >y. The first bound uses the narrow step range −B,...,B, and the second uses exactly those rails whose allowable interval is too short for any nonzero step. If d>B and B≥1 the first formula gives d>Q^(1/(2B+1)); with B=0 it simply requires Q|d. For triples it reduces the two-point degree from 2i−1 to at most i. More generally it is the marked progression length, not just the number of pairwise differences, that shrinks the allowable step residues.

## A uniform local obstruction from the smooth gap theorem

Assume i≥2 and take y between 2i and cY(n), where Y(n)=log_2(n)log_3(n)/log_4(n) and c is sufficiently small as in the [rational-strip proof](https://github.com/eliottcassidy2000/math/commit/d125e3a2e2d9aebee11bb1d77a6f913fa6f5587b). At most one of the first i numerator terms is y-smooth for all sufficiently large n: the [Stewart gap bound](https://arxiv.org/abs/2308.02444) used there gives a gap of order at least n^(1/2), not merely a gap greater than three. Hence if h≥3 there is a rail at offset zero or one. It excludes the degeneracy d≤B: such d has least representative d at that rail, and (h−1)d≥2. Also at least min(i,h−1)−1 of the first min(i,h−1) terms have a prime >y. The whole-rough-divisor condition implies

    d > y^(min(i,h−1)−1).

Thus in this range no three missed columns lie on a progression with step at most y. This conclusion is deterministic on each sufficiently large row; it is separate from the growing-index estimates for how often an individual miss can occur.

## Exact replay

The replay checks 75,288 individual prime-power step counts and 2,052,794 arithmetic words in literal Pascal rows. It tests the local CRT condition and the original common-prime predicate separately.

```js
function replay(){
 const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true};
 const mod=(a,m)=>(a%m+m)%m;let checks=0;
 for(let p=3;p<=31;p++)if(prime(p))for(let Q=p;Q<=220;Q*=p)
 for(let a=0;a<=Math.min(12,Math.floor((Q-1)/2));a++)for(let h=2;h<=9;h++)for(let d=0;d<Q;d++){
  let actual=0;for(let x=0;x<=a;x++){
   let yes=true;for(let r=1;r<h;r++)if(mod(x+r*d,Q)>a){yes=false;break}if(yes)actual++;
  }
  const expected=Math.max(0,a+1-(h-1)*Math.min(d,Q-d));
  if(actual!==expected)throw Error([p,Q,a,h,d,actual,expected]);checks++;
 }
 let words=0,full=0;
 for(let n=16;n<=175;n++)for(let i=3;i<=Math.min(9,n/2-1);i++){
  let rail=[];
  for(let a=0;a<i;a++)for(let p=2*i+1;p<=n-a;p++)if(prime(p)&&(n-a)%p===0){let q=p;while((n-a)%(q*p)===0)q*=p;rail.push([a,q,p]);}
  if(rail.length<1)continue;
  let C=[1n];for(let j=1;2*j<=n;j++)C.push(C.at(-1)*BigInt(n-j+1)/BigInt(j));
  const missing=Array.from({length:C.length},(_,j)=>j>i&&rail.every(([a,q,p])=>C[j]%BigInt(p)!==0n));
  for(let d=1;d<=12;d++)for(let h=2;h<=8;h++)for(let j=i+1;j+(h-1)*d<C.length;j++){
   const good=rail.every(([a,q])=>{let e=d%q;if(2*e>q)e-=q;let b=j%q;return b<=a&&b+(h-1)*e>=0&&b+(h-1)*e<=a;});
   const brute=rail.every(([a,q])=>Array.from({length:h},(_,r)=>(j+r*d)%q).every(x=>x<=a));
   if(good!==brute)throw Error("CRT local");
   if(!brute&&Array.from({length:h},(_,r)=>missing[j+r*d]).every(Boolean))throw Error("Pascal witness");
   words++;if(good)full++;
  }
 }
 return {checks,words,full};
}
console.log(replay());
```
