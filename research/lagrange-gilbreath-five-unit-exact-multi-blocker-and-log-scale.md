# Four marked starts give the exact five-unit periodic ceiling

[Littlewood's first blocker](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md) bounds runs of positive q-multiples in the second normalized row when half-gaps are capped at q+5 and q≡1 mod 3. The only recurring mod-3 word up to reversal is W=(3,q+4,q+5,4). Here is an exact all-prime criterion for its **pure periodic** substrings. The bounded nonperiodic ends are not included. There is also a sharp logarithmic order in q for admissible words, not just sharp dependence on the first blocker p.

## The shared mark is the starting position modulo four

Set S=2(q+8) and A=(0,3,q+7,2q+12) in half-gap units. For an odd prime p not dividing S, the positions at which the marked point residue is zero are
```
 H_p = {4(-A_i / S mod p)+i : 0≤i<4},
```
on a circle of circumference 4p. Another omitted residue translates these positions by a whole number of blocks. Thus for a fixed starting position f mod 4, the most raw gaps one can protect at p is C_p(f): between each successive pair of hits h<h', take the first integer s>h congruent to f mod 4, and maximize h'−s−1, treating a negative value as no nonempty span of marked points there. The subtraction protects both endpoints of every gap. At odd p dividing S, the four half-offsets occupy a proper subset of residues: for p=3 they occupy two, and for p≥5 there are at most four. Such primes impose no restriction. All inputs are even gaps, so p=2 imposes none on an odd start.

The exact all-prime ceiling in raw gaps is
```
       max_(f mod 4) min_(odd p not dividing S) C_p(f).
```
For every length beneath a fixed phase's ceiling, the forbidden residue can be avoided modulo each tested prime independently, but the phase f must be the **same** at all primes. Testing only primes up to one more than the first-blocker raw ceiling suffices, since larger primes cannot be covered by the marked points. The Chinese remainder theorem can combine the residue choices. Reversal only permutes phases and reverses the intervals. Each pure second-row sequence has two fewer entries than its raw-gap tape. The [earlier marked-reset atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c8c714661815b226c0538c5bad8718e03dc08c03/abstract-concepts/gilbreath-gap-template-marked-reset-budget.md) similarly shows why an unmarked state does not capture how two parts can be joined.

At q=727 the first blocker 11 allows 25 raw gaps, but including p=13 reduces the four phase capacities to (13,13,12,11), so the exact ceiling is 13 raw gaps or 11 pure outputs. Among 1,609 eligible primes q≤30,000, later blockers lower the first-blocker optimum at 212. The formula agrees with direct residue-set enumeration in 3,940 phase-and-length tests with q≤1,000. These are admissibility results, not placements on actual prime gaps.

## The logarithmic order in q cannot be improved for admissible words

Let L be any admissible exponent in [Linnik's least-prime theorem](https://arxiv.org/abs/0906.2749), so the least prime in a unit class mod M is O(M^L). For infinitely many q as above there are admissible words in this model with
```
      number of positive q-multiple outputs ≥ (1/L−o(1)) log q.
```
To see the quantitative step, take a large prime p and choose j near 3p/7 as in Littlewood. Avoid j=0 and the one choice that would force q=0 mod p. Fix q mod p by 2(q+8)j=1. The four-cut construction now determines a pure periodic substring with n=(20/7)p+O(1) raw gaps using that residue, including its start phase. For every other odd prime ≤n+1 impose q≡−8; impose odd parity as well. Then the first blocker is p, no other prime can cover the word, and the combined class is a unit class (in particular q≡1 mod 3). Its modulus M is the primorial through n+1. The prime number theorem gives log M=(1+o(1))n. Linnik chooses an actual prime q in this class with log q≤(L+o(1))n. Conversely the product of the odd primes less than p divides q+8, so q→∞ along this construction. Removing two entries changes no leading ratio.

This proves logarithmic sharpness in the admissible model. Under Dickson the same words occur as actual consecutive-prime blocks: assign each unmarked odd position a different auxiliary prime larger than the whole span, force it composite by CRT in the base point, and apply Dickson to the marked positions. Their affine forms remain admissible because each guard prime avoids the marked offsets and the unguarded primes see the original admissible pattern. Without Dickson neither existence of actual blocks of this size nor an unrestricted consecutive-prime gap bound follows.

## Replay for the pure ceiling

```js
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
const P=primes(30000);
const mod=(x,p)=>(x%p+p)%p;
function caps(q,p){
 let S=2*(q+8),A=[0,3,q+7,2*q+12];
 if(S%p===0)return [Infinity,Infinity,Infinity,Infinity];
 let j=1;while(j*S%p!==1)j++;
 let H=A.map((a,i)=>4*mod(-a*j,p)+i).sort((a,b)=>a-b);
 return Array.from({length:4},(_,f)=>Math.max(...H.map((h,i)=>{
   const s=h+1+mod(f-h-1,4),b=H[i+1]??H[0]+4*p;
   return Math.max(-1,b-s-1);
 })));
}
function best(q){
 const p0=P.find(p=>p>2&&(q+8)%p!==0);
 const first=caps(q,p0),last=first.slice(),by=[];
 for(const p of P)if(p>p0&&p<=Math.max(...first)+1){
   const c=caps(q,p);
   if(c.some((x,i)=>x<last[i]))by.push(p);
   for(let i=0;i<4;i++)last[i]=Math.min(last[i],c[i]);
 }
 return {q,p0,first,last,by};
}

const B=P.filter(q=>q>=11&&q%3===1).map(best);
if(B.length!==1609 || B.filter(b=>Math.max(...b.last)<Math.max(...b.first)).length!==212)
  throw Error("census");
const W=best(727);
if(W.first.join()!=="24,23,22,25" || W.last.join()!=="13,13,12,11")throw Error("727");
```

## Exact finite ceiling including ears and endpoints

Each first difference in the normalized row is at most q+4. A positive multiple of q in the second row is therefore exactly q, and the corresponding first differences alternate r and q+r for one r∈{0,…,4}. Any raw gap touching a long transition lies in one of the two shores [1,5] and [q+1,q+5]. Every **interior** raw gap touches a long transition. The two endpoints, if attached by short steps, can sit outside the shores, but each is within four of a shore. Allow both extra endpoint gaps explicitly.

For an admissible word the marked mod-3 graph in the first-blocker note then gives at most six off-cycle shore gaps, and at most one visited cycle. The cyclic portion is a pure substring bounded by the multi-prime test above. So the full admissible raw word cannot exceed the pure ceiling plus eight. This gives a finite search for each q: build the alternating differences and reject a prefix the instant it covers all residues of any prime. No rejection can be undone by appending. The short endpoint allowances are an overestimate for bounding size, but their legality is checked exactly in the search.

For q=(13,73,337,547,727,937) the exact full admissible raw ceilings are (15,12,13,13,14,28); subtract two for the second row. At 727 the first-blocker pure optimum 25 was not just slightly optimistic: even after adding the ears and endpoint exceptions the exact full admissible ceiling is 14 raw gaps, or **12 outputs**. The word (730,731,3,4,732,731,3,4,732,731,3,4,732,731) attains it in the admissible model. For actual primes larger than the testing primes the same finite test is necessary; early exceptional actual starting points are a separate finite check.

```js
function full(q,B){
 const shores=new Set([1,2,3,4,5,q+1,q+2,q+3,q+4,q+5]),P=primes(B+1);
 const V=[...new Set([...shores].flatMap(a=>Array.from({length:9},(_,i)=>a+i-4)))].filter(a=>a>=1&&a<=q+5).sort((a,b)=>a-b);
 let best=[],count=0,draw=[];
 for(let r=0;r<=4;r++)for(let l of [0,1])for(const a of V){
  const visit=(w,S,ln,z)=>{
    if(P.some(p=>p<=S.length&&new Set(S.map(x=>x%p)).size===p))return;
    if(w.length>=3){count++;if(w.length>best.length){best=w;draw=[]};if(w.length===best.length)draw.push([r,w]);}
    if(w.length===B||w.length>1&&!shores.has(w.at(-1)))return;
    for(const b of V)if(Math.abs(w.at(-1)-b)===r+q*ln)visit([...w,b],[...S,z+2*b],1-ln,z+2*b);
  };visit([a],[0,2*a],l,2*a);
 }
 return {q,B,length:best.length,count,draw};
}
const Q=[13,73,337,547,727,937];
const Y=Q.map(q=>full(q,8+Math.max(...best(q).last)).length);
if(Y.join()!=="15,12,13,13,14,28")throw Error(Y);
```

For the six displayed q values the early exception can also be removed. If a raw prefix of length N+1 exceeds the admissible ceiling N, some prime at most N+2 covers all its points. On actual consecutive primes its first prime is therefore at most N+2. The following checks all those early starts (beginning with 3, so that half-gaps are integral). None works. Thus the six admissible output ceilings above are also unconditional upper bounds for **actual** consecutive primes under their individual half-gap caps, without asserting attainment.

```js
for(let j=0;j<Q.length;j++){
 const q=Q[j],n=Y[j];
 for(let i=1;i<P.length&&P[i]<=n+2;i++){
   const G=P.slice(i,i+n+2).slice(1).map((p,t)=>(p-P[i+t])/2);
   const D=G.slice(1).map((x,t)=>Math.abs(x-G[t]));
   const E=D.slice(1).map((x,t)=>Math.abs(x-D[t]));
   if(Math.max(...G)<=q+5&&E.every(x=>x>0&&x%q===0))throw Error("early exception");
 }
}
```
