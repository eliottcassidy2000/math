# Repeating the mixed Pascal seam: exact wheel horizons

Let k≥4 be a power of two. Use A=(C+K,C) repeated k times and F=2k copies of C+5K, with positive even C,K, C<3K, and C≡K≠0 mod 3. Repeat the complete AFA motif R times. The first left-edge value above C+K still occurs at depth 2k and equals 4K, by the [single-motif test](https://github.com/eliottcassidy2000/math/blob/85d270ea440e2d8d7468e5613494acd68673e83d/research/gilbreath-alternating-full-alternating-third-wheel.md). Its cone stops before the third block, much less the second motif. The common origin after adding repetitions is a separate issue.

## The prime-by-prime clock

Let S be all prefix sums of one motif, including both endpoints, and put D=6k(C+2K), its total. At a prime p the complete residue set is S+{0,D,…,(R−1)D}. If D is a unit, normalize S by dividing by D, sort its distinct residues, and take the largest successive gap including the wrap gap. This largest gap is the **smallest** R filling the wheel: each point covers R consecutive residues starting there, and no earlier starting point reaches further. Endpoints must be included in S (it already contains residues 0 and 1 after normalization). If D vanishes, indefinitely many repeats give simply S mod p.

There is an exact infinite-repeat local test at every p≥5. If C and K both vanish it passes. Otherwise D must vanish for indefinite legal repetition, which gives C=−2K mod p and K a unit. Divide by 3K and center so that the full block runs from −k to k. The alternating blocks' even-index endpoints lie on that base interval, and the odd-index points together give the second interval [-k,k−1]+2/3. Thus the two cyclic intervals have lengths 2k+1 and 2k. If p≤2k+1 the first already fills. Otherwise translate to [0,2k] and [r,r+2k−1] with r=2/3 mod p in [0,p−1]. The second covers the complement of the first exactly if p−2k≤r≤2k+1. For p≡1 mod 3 this is p≤3k+1, and for p≡2 mod 3 it is p≤3k (the other inequality is redundant in each case). Equivalently, every p≤3k+1 needs C=K=0 to allow indefinite repeats, whereas for p>3k+1 the single congruence C+2K=0 suffices. The ternary wheel is always legal under the stated mod-3 hypothesis, and parity is covered by the even gaps. No pair of strictly positive integers C,K works for unbounded repetition across all primes, since any prime p≥5 not dividing the positive integer D will eventually fill.

## Exact optimization at width eight

For one motif the known optimum is 2730. For two it is **210210**, uniquely C=10010, K=40040. For three it is **6306300**, uniquely C=1151150, K=1031030. The projective mod-p checks below show that both C and K must be divisible by 5,7,11,13 for R=2 already. Thus divide both by 10010 including parity. Every prime above 24R+1 passes by cardinality, and the normalized search is finite up to the displayed witnesses. These are sharp minima in this repeated *identical-motif* family, not lower bounds on changing later motifs or on consecutive primes. At the one-motif optimum the earliest obstruction on repetition is already p=11 (also p=13 and p=19).

The sorted circular discrepancy gaps in the [Rule 30 consecutive-window card](https://github.com/eliottcassidy2000/abstract-structures/blob/2e357234cad682b9e18a840e0ae4eb0d3212a0cf/concepts/exact-vs-noisy-traces/rule30-one-anchor-noisy-consecutive-windows.md) are the same finite mechanism, with a different meaning for the marked points. The [September archive](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/05-knowledge/results/forest_20260926_gilbreath.md) separates actual gap metrics from their edge trace. [Odlyzko's paper](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf) applies a cap of 2 on a whole appropriate row to propagate protection from the leading 1. The first-hit address here neither asserts that cap nor describes the row anchored at the prime 2.

## Replay

```js
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1;};
const md=(x,p)=>(x%p+p)%p;
const inv=(x,p)=>{for(let a=1;a<p;a++)if(md(a*x,p)===1)return a;throw Error('zero');};
const offsets=(k,C,K)=>{let a=[0];for(let i=0;i<6*k;i++)a.push(a.at(-1)+(i<2*k||i>=4*k?(i%2?C:C+K):C+5*K));return a;};
function horizon(a,p){
 let d=md(a.at(-1),p);
 if(!d)return new Set(a.map(v=>md(v,p))).size===p?0:Infinity;
 const scale=inv(d,p),s=[...new Set(a.map(v=>md(v*scale,p)))].sort((x,y)=>x-y);
 return Math.max(p+s[0]-s.at(-1),...s.slice(1).map((x,i)=>x-s[i]));
}
function optimize(R,B){
 const P=[];for(let p=17;p<=24*R+1;p++)if(prime(p)){
 const ok=[];for(let j=0;j<=p;j++)ok.push(horizon(offsets(4,j===p?1:j,j===p?0:1),p)>R);
 const inverse=Array.from({length:p},(_,j)=>j?inv(j,p):0); P.push([p,ok,inverse]);
 }
 let best=B,W=[];
 for(let K=1;5*K+1<=best;K++)for(let C=K%3||3;C<3*K&&C+5*K<=best;C+=3){
 if(C%3===0)continue;
 if(P.some(([p,ok,inverse])=>{const q=K%p,c=C%p;return q?!ok[c*inverse[q]%p]:c?!ok[p]:false;}))continue;
 if(C+5*K<best){best=C+5*K;W=[];}
 W.push([C,K]);
 }
 return [R,best,W];
}
for (const p of [5,7,11,13]) for(let j=0;j<=p;j++)
 if(horizon(offsets(4,j===p?1:j,j===p?0:1),p)>2)throw Error([p,j]);
for(const [R,B,C,K] of [[2,21,1,4],[3,630,115,103]]){
 if(JSON.stringify(optimize(R,B))!==JSON.stringify([R,B,[[C,K]]]))throw Error(R);
 const P=[];for(let p=2;p<=24*R+1;p++)if(prime(p))P.push(p);
 const a=offsets(4,10010*C,10010*K),A=[];
 for(let j=0;j<R;j++)for(const x of a)A.push(x+j*a.at(-1));
 if(P.some(p=>new Set(A.map(x=>x%p)).size===p))throw Error('direct witness');
}
for(let k=4;k<=128;k*=2)for(let p=5;p<=8*k;p++)if(prime(p)){
 const A=offsets(k,p-2,1);
 if((horizon(A,p)===Infinity)!==(p>3*k+1))throw Error([k,p]);
}
```

## A free third letter changes the stationary test

The [free-letter width-eight witness](https://github.com/eliottcassidy2000/math/blob/df96cd36aec1be779a7acb937f48a93755b7e438/research/gilbreath-three-mixed-pascal-blocks-sharp-770.md) chooses the third letter 19. For any k, the motif of letters (1,5,19) now has return 6k(C+5K). Thus for p≥5 with K a unit, zero return is exactly C=−5K mod p; in that case the full block is stationary. Center at it and divide by 9K. The first alternating block starts at k, moves down by one per pair and takes its half-pair step −4/9; the third starts at 0, moves up by one per pair and takes its half-pair step 14/9. The return addresses from both blocks are [0,k]. Their half-pair intervals meet to give [0,k]+r, where r=5/9 mod p. So this wheel fills in the stationary branch exactly when p≤k+1 or p−k−1≤r≤k+1 (using the representative 0≤r<p). In particular every p>2k+2 can be cleared indefinitely on the stationary branch, in contrast to the 3k+1 cutoff for a repeated letter.

That local gain does not make the fixed minimum-gap tape repeatable. At width eight the explicit gaps (50,10), 210 and (770,10) return by 5040, and again wheels 11,13 and 19 already fill on the second copy. Altering later motifs rather than repeating the first is a genuinely different question; the linked free-letter proof allows unbounded gaps and so avoids this exact obstruction.

```js
// Run with prime() and horizon() above.
function freeThird(k,C,K){
 const s=[0];for(let i=0;i<6*k;i++){
 const g=i<2*k?(i%2?C:C+K):i<4*k?C+5*K:i%2?C:C+19*K;
 s.push(s.at(-1)+g);
 }
 return s;
}
for(let k=4;k<=128;k*=2)for(let p=5;p<8*k;p++)if(prime(p)){
 const r=(5*inv(9,p))%p;
 const fills=p<=k+1 || (r>=p-k-1 && r<=k+1);
 if((horizon(freeThird(k,2*p-5,1),p)===0)!==fills)throw Error([k,p]);
}
if([11,13,19].some(p=>horizon(freeThird(4,10,40),p)!==2))throw Error('free third');
```
