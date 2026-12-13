# Exact raw-cap apex depth under all prime congruences

Gauss's [two-gap wheel and maximum-height predicate](https://github.com/eliottcassidy2000/math/commit/0c970d77f5d4afa5a2bda0e004c170a2c0baeaa3) bound the length of the binary **input** to a maximal apex. Here keeping the marked twin-gap *position* cuts the depth further and gives an exact all-prime congruence criterion. Shannon independently obtained the depth-three cutoff at H=2 in the [prime wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/112e648ff251edacb5aeaf3bdafa3aa157d16287).

Let H≥2 cap the raw normalized gaps g=(gap/2)−1. Call a tuple of odd-prime offsets admissible when, for every prime, its offsets omit at least one residue. This describes local congruence possibilities, not the existence of actual consecutive primes. For an apex of height H at depth d, the d+1 input gaps have only normalized values 0,H by the maximum predicate. Their physical values are a=2 and b=2(H+1).

**Result.** In an admissible tuple the largest possible depth is 0 if H≡0 mod 3 and 1 if H≡1 mod 3. If H≡2 mod 3, consider every prime q≥5 not dividing b. Put t=2/b mod q in 1,…,q−1 and let
```
   B_q=q−2
   D_q=q−3                 if t=1
       =2q−t−2             if t≥2.
```
The sharp all-prime congruence depth is
```
   min_q min(D_q, 2^floor(log2 B_q + 1) − 1).
```
Equivalently, in the inner dyadic term, take the least power of two strictly bigger than B_q and subtract one. Thus no interaction among more moduli improves on the best single q used together with 3 **for this named apex predicate**. The least available q need not be the best. For H=104, q=11 gives depth 15, while q=13 cuts it to 10. The corresponding admissible prime-offset pattern has two gaps 210, a gap 2, then eight gaps 210.

## Keep the direction and the position, not just the block width

If H≡0 mod 3 then 2 and b have the same nonzero residue, so two steps are impossible above 3. If H≡1 they have opposite nonzero residues, so the two gap types alternate. XOR first gives all H and then all zeros. One gap is admissible in the first case; the two distinct gaps realizing depth 1 in the second case are admissible too: mod 3 their offsets hit only two classes, and all other odd primes are at least five.

Suppose H≡2. The gap b is divisible by 3, and gap 2 can appear at most once: it switches the prime residue from 2 to 1 and there is no way back along b. To get a positive-depth height-H apex there must be exactly one gap 2, because the constant normalized H word otherwise differences to zero. Write its position as k, with l gaps on the other side. The word is H^k 0 H^l in normalized units. At depth d=k+l≥1, XOR on {0,H} and Lucas say that the missing H at position k changes the zero baseline to H iff k is a submask of d, i.e. iff k & l = 0 (no carries). The d=0 maximum is a single H. The pair (0,0) in the following feasibility domain serves only as zero-depth bookkeeping.

## A truncated square, not independently optimized runs

For a wheel prime q∤b, write the last prime before the gap 2 in units of b as r. Its next residue is z=r+t mod q. Both r,z must be nonzero. A backward string of k unit steps ending at r avoids zero iff k≤r−1, and a forward string of l unit steps starting at z avoids zero iff l≤q−1−z. In the nonwrapping branch z=r+t, these inequalities are jointly feasible precisely when k+l≤q−t−2, with the branch empty if that right side is negative. For t=1 this is the whole feasible domain.

When t≥2, the wrapping branch uses q−t+1≤r≤q−1 and z=r+t−q. Eliminating r gives exactly k≤q−2, l≤q−2 and k+l≤2q−t−2: equivalently there is an integer r in the intersection of [q−t+1,q−1] and [k+1,2q−t−l−1]. The nonwrap domain is contained in this wrap domain. Hence the stated truncated square is exact. When q divides b, the q-condition is vacuous: choose r avoiding the two bad residues for the two constant runs. Prime 2 is automatic and the mod-3 start is forced but always legal.

All q constraints are axis-aligned squares with a sum cutoff. Their intersection retains B=min B_q and D=min D_q, with r chosen independently at each prime. Under k&l=0, every total up to min(D,P−1), where P is the smallest power of two greater than B, is feasible: put its highest binary digit into k and its remaining digits into l. Both are at most B. Larger totals cannot be bit-disjoint sums of k,l≤B. Since the formula commutes with taking the minimum, the best individual q already captures the exact congruence ceiling. The infinitely many checks are effectively finite: any q>d+2 is automatically harmless for a pattern with d+2 vertices, or use D_q≥q−3 and P−1≥q−2 to stop the minimization once future q cannot lower the current bound.

For H=2, b=6, q=5 has t=2, k,l≤3 and k+l≤6. But the no-carry total cannot exceed 3. This explains the difference between the seven-gap input bound and the depth-three apex bound. The consecutive primes 47,53,59,61,67 give k=2,l=1 and attain the ceiling. For H=104, b=210, q=11 and q=13 give (B,D)=(9,18),(11,10), hence their intersection gives depth 10 with k=2,l=8. All larger primes are automatic, so this is an admissible offset tuple. The bound applies to actual prime blocks when their primes exceed the controlling q, with no assertion of unconditional attainment at H=104.

## What arithmetic is still missing

For a finite admissible offset tuple, Dickson's conjecture together with a CRT guard would realize the members as consecutive primes: give each undesired intermediate offset a different prime divisor larger than the span, retain the chosen offsets as nonzero in those moduli, and use the admissibility of the desired forms on that progression. This makes the sharp ceiling conditional for actual consecutive primes in general, not a proof that the cutoff is attained unconditionally. It also gives no universal method to apply the cutoff repeatedly: later difference rows are not raw prime gaps, as the [Chase–Hunter–Tao deterministic reduction](https://arxiv.org/html/2607.08712v1#S5) requires.

Three retained tools: [first-arrival currying](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/diagonal-rank-and-curried-first-arrival.md) distinguishes the marked position from an unmarked word; the [unit wall](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/triangular-seed-curried-fold-and-gilbreath-unit-wall.md) highlights dyadic rather than linear clock lengths; the [second-row OR test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md) shows the new observation needed after the first cut. None lets one substitute an arbitrary deep block for a prime input.

## Replay

The bounded replay independently evolves literal absolute differences on every legal word of the finite single-prime wheels for 2≤H≤480, then checks bit-disjoint splits against all residue classes across 1,892 candidate patterns.

```js

const mod=(a,q)=>(a%q+q)%q;
const prime=q=>{for(let k=2;k*k<=q;k++)if(q%k===0)return false;return q>1;};
function ideal(H,forcedQ){
 if(H%3===0)return [5,0,0];
 const b=2*(H+1), step=H%3===1?b+2:b;
 let q=forcedQ??5;while(!prime(q)||step%q===0)q++;
 if(H%3===1)return [q,1,0];
 let t=1;while(mod(b*t,q)!==2%q)t++;
 let P=1;while(P<=q-2)P*=2;
 return [q,t===1?q-3:Math.min(2*q-t-2,P-1),t];
}
function brute(H,q){
 const M=3*q;
 let seen=0, best=-1;
 function walk(v,a){
  for(const x of [0,H]){
   const w=(v+2*(x+1))%M;
   if(w%3===0||w%q===0)continue;
   const z=a.concat(x); let t=z;
   while(t.length>1)t=t.slice(1).map((v,j)=>Math.abs(v-t[j]));
   if(t[0]===H)best=Math.max(best,z.length-1);
   if(z.length>2*q)throw Error("supposed finite wheel");
   seen++;walk(w,z);
  }
 }
 for(let r=1;r<M;r++)if(r%3&&r%q)walk(r,[]);
 return [best,seen];
}
let words=0;
for(let h=2;h<=480;h++){
 const [q,d]=ideal(h),[g,w]=brute(h,q);
 if(g!==d)throw Error([h,q,d,g].join());
 words+=w;
}
function realize(H,k,l){
 let offsets=[0];for(const x of [...Array(k).fill(H),0,...Array(l).fill(H)])
   offsets.push(offsets.at(-1)+2*(x+1));
 for(let p=2;p<=offsets.length;p++)if(prime(p)&&new Set(offsets.map(v=>v%p)).size===p)return false;
 return true;
}
function fullIdeal(H){
 const [q,d]=ideal(H);
 if(H%3!==2)return d;
 let best=d;
 for(let p=q+1;p<=d+2;p++)if(prime(p)&&(2*(H+1))%p)best=Math.min(best,ideal(H,p)[1]);
 return best;
}
let patterns=0;
for(let h=2;h<=480;h++)if(h%3===2){
 const d=ideal(h)[1];let j=-1;
 for(let x=0;x<=d;x++)for(let y=0;y+x<=d;y++)if(!(x&y)){
  if(realize(h,x,y))j=Math.max(j,x+y);patterns++;
 }
 if(j!==fullIdeal(h))throw Error([h,d,j,fullIdeal(h)].join());
}
if(!realize(104,2,8)||fullIdeal(104)!==10)throw Error("210-gap example");

```
