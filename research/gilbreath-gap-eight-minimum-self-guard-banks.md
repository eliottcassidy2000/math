# Exact minimum guard banks for the six gap-eight extremizers

Use the [six named cap-eight templates and their addresses](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md). Assume the forced CRT address modulo 23# and a start greater than 31. The [self-guard principle](https://github.com/eliottcassidy2000/math/blob/23b63a0714e88cbbf2d10b9d5c79218deca92ed3/research/gilbreath-extremal-runs-self-guarded-at-both-ends.md) makes a larger admissible template impossible if an omitted interior site or an extension within the cap happens to be prime. Here is the **minimum** subset of odd primes from the forced address sufficient to certify all those sites composite by direct divisibility.

For the six 188-wide templates, the minimum is six guard primes (in addition to parity, which excludes all odd offsets from the odd start). Every template accepts the common bank {3,5,7,11,13,19}. Four of the six, at addresses 133257821, 74549171, 148543511, 89834861, allow precisely two optimal banks: the common one, or replace 13 by 17. The other two, at addresses 203708201, 19384481, allow two additional optimal banks: {3,5,7,13,17,19}, {3,5,7,13,19,23}.

**Proof and replay.** Use the six lists T and matching first-start residues X in the linked pattern note. Include every omitted even offset from −8 through 196 inclusive: these are the possible extras within the run or within cap eight of either end. Test coverage by the following 256 guard choices:
~~~js
const X=[133257821,203708201,74549171,148543511,19384481,89834861];
const P=[3,5,7,11,13,17,19,23];
// T contains the six offset lists from the linked cap-eight note, in the same order.
const solution=T.map((t,i)=>{
 const H=Array.from({length:103},(_,j)=>2*j-8).filter(h=>!t.includes(h));
 const out=[];
 for(let b=0;b<1<<P.length;b++){
   const S=P.filter((_,j)=>b>>j&1);
   if(H.every(h=>S.some(p=>(X[i]+h)%p===0)))out.push(S);
 }
 const m=Math.min(...out.map(s=>s.length));
 if(m!==6)throw Error('wrong minimum');
 return out.filter(s=>s.length===m);
});
if(solution.map(s=>s.length).join()!=='2,4,2,2,4,2')throw Error('guard counts');
~~~
In particular 3,5,7,19 have private witness sites for every template; the remaining omissions force a choice of at least two other primes. For example at address 203708201, after those four primes the sites at offsets 18,62,96 have available divisor sets {11,13}, {11,17,23}, {13,17}. All three pairs of sets do not share a single prime, so at least two are necessary. At address 133257821 there is additionally the private 11 witness at offset 128.

This is an exact set-cover statement for divisors forced by the given address. It does not say a particular numerical translate could never use fewer primes if non-forced larger divisors are allowed. In particular if all 41 listed sites are prime at such a start, the guard bank alone certifies both consecutiveness and maximality. Their primality remains unproved.
