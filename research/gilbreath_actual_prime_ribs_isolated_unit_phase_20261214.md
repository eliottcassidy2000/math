# Isolated unit phases force two hot Gilbreath ribs on actual primes

Let the top row be the half-gaps between consecutive odd primes. Write D for adjacent absolute difference and call a cell above H hot, with H a positive integer. **For every fixed H, arbitrarily long blocks of actual consecutive primes have two hot diagonal ribs: from the two exterior half-gaps, both ribs stay above H all the way until their descendant cells are adjacent.** In every sufficiently large prime-value range below 2X one can take the block to contain at least c_H log log X primes, with the complete pair of ribs supported by primes between √X and 2X. All cells strictly between these ribs are 0 modulo a fixed odd modulus m depending on H. They need not be small. No bound on the other rows or on the initial-column cooling time follows.

This is complementary to [Fermat's actual-prime hot collars](https://github.com/eliottcassidy2000/math/blob/9b86c42b83a8b3e8fa61790f6d91454f808007d6/research/fermat_gilbreath_genuine_prime_cool_islands_two_hot_collars_20261214.md): those use huge exterior gaps and small interior entries to prevent sign changes, at a fixed depth in each short interval. Here **sign changes are allowed**, the lower bound covers a logarithmically growing depth, and interior entries are only controlled modulo m. Neither result contains the other.

## A modular phase that keeps a boundary hot

Choose an odd m and a unit a mod 2m such that
```
gcd(a+2j,m)>1  whenever  0<|j|≤H .
```
There is always such a pair. Take m to be the product of the odd primes up to 2H+1 and a new prime ℓ>2H+1. Require a≡1 at those small primes (and a odd), and a≡2 mod ℓ. For j≠0,−1 in the displayed range, |1+2j| is an odd number between 3 and 2H+1, so a small prime kills that direction. The new prime kills j=−1. With ℓ the next prime, log m=(2+o(1))H by the prime number theorem. This is an upper bound on the cost of the mark, not a sharp asymptotic.

Take a *maximal* run p_i,…,p_(i+r−1) of consecutive primes in the class a mod 2m, with both exterior primes greater than 2m. Its r−1 internal half-gaps are multiples of m. Let G be either exterior half-gap. The outside prime has a different reduced phase, so G is not 0 mod m. Nor can G be congruent to any of ±1,…,±H: that would make the outside prime congruent to a+2j with 0<|j|≤H, hence nonunit. The geometric move (one more layer along the rib) is the fold x ↦ |x−y| against a sibling y from the interior. Every such y is 0 mod m, so the rib remains in the two-element orbit {G,−G} mod m. No member of this orbit has an integer representative in [0,H]. Thus both ribs stay hot at all depths 0,…,r−1. At depth r−1 the two cells are adjacent; the next fold compares them against **each other**, so the proof ends there.

This uses the [atlas distinction between address and survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). The rib geometry provides the same sibling source at each step, but survival comes from a different mark: the reflection orbit on the odd multiplication-table phase. Merely seeing a nonzero residue is insufficient to distinguish height 1 from orange; the isolated unit phase removes all those low representatives.

## A growing-depth supply of genuine runs

Apply [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) with fixed modulus 2m, phase a, and fixed small ε. For sufficiently small positive c (depending on the fixed setup), there are ≫ π(X)/(4m)^(exp(C floor(c log log X))) starts p≤X of runs of at least floor(c log log X)+1 consecutive same-phase primes, of span at most ε log X. Choose c with Cc<1; the denominator is then X^o(1), so this lower bound is much larger than √X, so one of those starts is >2√X. The end is below X+ε log X. Choose a reduced phase b≠a. The prime number theorem in that fixed arithmetic progression supplies a separator in [√X,2√X] and another in [3X/2,2X] for all sufficiently large X. Extend the run in phase a maximally between these separators. The immediate exterior primes are then genuine prime-sequence neighbors (no omitted prime) and lie between √X and 2X. This proves the asserted growing-depth conclusion for each fixed H. The depth bound is not uniform when the modulus grows with X.

## Smallest odd moduli, and an actual reflection

Because 2 is invertible mod m, set b=a/2 mod m. The condition is that the unit b have both cyclic distances to the nearest other units at least H+1. This turns the modulus minimization into a test on cyclic reduced unit gaps. Exhaustive scanning of smaller odd m gives minima 15, 105, 1155, 1155 for H=1,2,3,4 respectively. The odd marked phases 7 mod 30, 121 mod 210, 1171 mod 2310, 2099 mod 2310 attain those minima.

In the first two million, one run for phase 7 mod 30 is
```
642419 | 642427, 642457, 642487, 642517 | 642527 .
half-gaps: 4, 15, 15, 15, 5
rib pairs: (4,5), (11,10), (11,10), (11,10).
```
Here the ribs grow on the first fold; they are not slowly draining large source gaps. The apex after the two ribs meet is 1. This is a local apex, not the Gilbreath leading column.

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
function table(maxH,limit){
 const out=Array(maxH+1).fill(null);
 for(let m=3;m<=limit&&out.slice(1).includes(null);m+=2){
  const U=[];for(let u=0;u<m;u++)if(gcd(u,m)===1)U.push(u);
  for(let j=0;j<U.length;j++){
   const a=U[j],p=j?U[j-1]:U.at(-1)-m,n=j+1<U.length?U[j+1]:U[0]+m;
   const H=Math.min(a-p,n-a)-1;
   for(let h=1;h<=Math.min(maxH,H);h++)if(!out[h])out[h]=[m,a,(2*a)%m,a-p,n-a];
  }
 }return out.slice(1);
}
console.log(JSON.stringify(table(4,1155)));
function rails(limit,qs){
 const C=new Uint8Array(limit+1),P=[];
 for(let i=2;i<=limit;i++)if(!C[i]){P.push(i);if(i*i<=limit)for(let j=i*i;j<=limit;j+=i)C[j]=1;}
 return qs.map(([H,Q,a])=>{
 let best=null;
 for(let i=1;i<P.length-1;i++)if(P[i]%Q===a&&P[i-1]%Q!==a){
  let j=i;while(j<P.length&&P[j]%Q===a)j++;
  if(j===P.length)break;
  if(P[i-1]>Q&&(!best||j-i>best.r)){
   let A=Array.from({length:j-i+1},(_,k)=>(P[i+k]-P[i+k-1])/2);
   const ribs=[];
   while(A.length>=2){const L=A[0],R=A.at(-1);if(Math.min(L,R)<=H||A.slice(1,-1).some(x=>x%(Q/2)))throw Error("rib");
    ribs.push([L,R]);A=A.slice(1).map((x,k)=>Math.abs(x-A[k]));
   }
   best={r:j-i,primes:P.slice(i-1,j+1),ribs};
  }
  i=j-1;
 }
 return [H,Q,a,best];
 });
}
console.log(JSON.stringify(rails(2000000,[[1,30,7],[2,210,121],[3,2310,1171],[4,2310,2099]])));
```

The remaining obstruction for Gilbreath is still the location of hot cells relative to the **first** prime. The constructed depth is tiny compared to the horizontal prime index. This proves neither that the ribs can approach the red wall nor that all other hot paths avoid it.
