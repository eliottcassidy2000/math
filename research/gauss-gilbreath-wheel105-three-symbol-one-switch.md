# Wheel 105 reduces the three-symbol Gilbreath exit fiber to one switch

Fix a starting odd integer x and a half-gap count n. All marked sites, including x, must be units modulo an odd wheel W. Half-gaps belong to {1,2,3}. The report is the exact total span and the integer apex of every prefix difference triangle.

**If 105 divides W, the report has at most two preimages, uniformly in n.** When two exist, they differ in one adjacent swap of half-gaps 1 and 3. This is sharp for every finite wheel containing 105. In contrast, wheel 15 has exponential optimal growth 2^(1/7); wheel 3 has 4^(1/5) as in the [previous exit-fiber calculation](https://github.com/eliottcassidy2000/math/blob/61b955bd21e42aefd19a56838cae83a30b4b9df8/research/gauss-gilbreath-three-symbol-exit-fibers-exact-wheel3.md). This is a cap-three theorem for marked wheel-admissible sites, not an unrestricted Gilbreath theorem.

## Exact tensor decomposition

The binary Pascal transform recovers every position of half-gap 2 from the parity of the prefix apices. Before the first 2, subtract 1 and divide by 2 in the initial 1/3 word; a second Pascal inversion recovers that binary word exactly. After the first 2, apices are binary. Indeed translate the input to {0,1,2}. A height-2 apex forces an all-even support: at depth one this is immediate; at higher depth one parent has height 2, so all but one raw input is even by induction. The other parent has height 0, whose Pascal parity has coefficient one on the one remaining endpoint. Thus that endpoint is even too. A raw 2 translates to 1, ruling out height 2. Words with no 2 have no ambiguity.

Between successive 2s there is exactly one 1 by the mod-3 wheel (the actual steps are 2,4,6); the other entries are 3s. After the final 2, there can be at most one 1; its presence is pinned by span. Each completed block, consisting of t odd symbols and its following 2, advances by 6t independently of its chosen position. Its actual starting wheel residue is therefore fixed by the report; so is the final block's starting residue. The choices really tensor: count legal positions independently inside each block and multiply.

## Wheel 15: the branching cycle

A block containing one 1 has at most seven odd symbols, since four successive 3s visit zero modulo 5 from every nonzero starting residue. For a block of t odd symbols starting at residue s, try all positions j=1,...,t of the physical increment 2, with physical increment 6 elsewhere and with final increment 4 for a completed block. Reject if a cumulative site is zero modulo 5. This tiny test yields exactly one branching completed edge: 1 to 3 with length 3 (t=2), each position legal. The only branching terminal block is the same swap, starting at 1, with length 2 (no following 2). The shortest return from 3 to 1 has length 4: the only outgoing completed transfers from 3 are to 1,2,3 of lengths 4,5,6 respectively. Thus a width-n word has at most floor((n+4)/7) branching choices. The upper bound is attained at n=7b-4 for every b>=1: take x=7, a leading 2, then b-1 circuits of lengths 3 and 4, then the branching terminal block. Hence the maximal count is 2^((1/7)n+O(1)) along its sharp subsequence, with a global 2^floor((n+4)/7) bound.

## Wheel 105: branching cannot recur

Use the same test modulo 35. For t=2, both placements of the 1 are legal iff s,s+2,s+6,s+8 are units mod 35 and additionally s+12 is a unit in the completed case. The mod-5 check already rules out branching at other widths. Completed branching edges are precisely 11 to 23 and 31 to 8. Branching terminals start at 11,16,31. From the completed branch endings, this is the entire reachable subgraph (clean edges, with no others):
- 8,13: no outgoing edge.
- 23: to 6 and 12.
- 6: to 12,1,13.
- 12: to 1,13.
- 1: to 13.

Thus after a branching block no later block, including the terminal one, can branch. This proves the uniform bound and the single-swap description. Any added wheel prime only deletes paths. Sharpness survives any finite set of added primes: at x=97 the reports of (2,1,3,2) and (2,3,1,2) coincide, and the union of their marked offsets is {0,4,6,10,12,16}. At any prime at least 11 this forbids at most six classes of x. CRT lets the translated witness survive all added primes simultaneously with x=97 mod 105.

A consecutive-prime control: 12907,12911,12917,12919,12923 has wheel-admissible doppelgänger 12907,12911,12913,12919,12923. The twin middle point is composite (12913=37*349). Under the promise of genuine adjacency, just the single earlier candidate in the switched interval needs a prime test: if prime it must be the next prime; if composite it cannot belong to the tape. The bound does not certify arbitrary tapes with larger half-gaps nor a finite-wheel inference of primality.

## Literal short check

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const follow=(s,t,j,M,last)=>{
 let v=s;
 for(let i=0;i<t+last;i++){
  v=(v+(i===t?4:i===j?2:6))%M;
  if(gcd(v,M)!==1)return null;
 }
 return v;
};
for(const M of [5,35]){
 let E=[],A=[];
 for(let s=1;s<M;s++)if(gcd(s,M)===1)for(let t=1;t<=7;t++)
 for(const last of [0,1]){
  const ys=Array.from({length:t},(_,j)=>follow(s,t,j,M,last)).filter(x=>x!==null);
  if(last&&ys.length) E.push([s,ys[0],t+1,ys.length]);
  if(!last&&ys.length>1) A.push(s);
 }
 const assert=(x)=>{if(!x)throw Error("replay");};
 const branch=E.filter(e=>e[3]>1);
 assert(JSON.stringify(branch)===(M===5?"[[1,3,3,2]]":"[[11,23,3,2],[31,8,3,2]]"));
 assert(A.join()===(M===5?"1":"11,16,31"));
 if(M===35)for(const [,end] of branch){
  const reach=new Set([end]);
  for(const s of reach) for(const e of E)if(e[0]===s)reach.add(e[1]);
  assert(!branch.some(e=>reach.has(e[0]))&&!A.some(s=>reach.has(s)));
 }
 let count=0,max=0;
 for(let x=1;x<3*M;x++)if(gcd(x,3*M)===1){
  const seen=Array.from({length:14},()=>new Map());
  const walk=(a,y,span)=>{
   if(a.length){
    let b=a.slice(),l=[b[0]];
    while(b.length>1){b=b.slice(1).map((v,i)=>Math.abs(v-b[i]));l.push(b[0]);}
    const m=seen[a.length],key=span+":"+l,z=(m.get(key)??0)+1;
    m.set(key,z);max=Math.max(max,z);count++;
   }
   if(a.length===13)return;
   for(let g=1;g<=3;g++)if(gcd(y+2*g,3*M)===1)walk([...a,g],y+2*g,span+g);
  };
  walk([],x,0);
 }
 assert(M===5?count===1827&&max===4:count===1295&&max===2);
}
~~~

This complements [the wheel-105 cooled reserve](https://github.com/eliottcassidy2000/abstract-structures/blob/a4e477333e10659d52e4cef30d39dd179fb5e0b2/concepts/marked-path-jet-comparison/gilbreath-wheel-cap-dyadic-zero-reserves.md): that construction controls height in a richer gap alphabet, whereas the present transfer controls distinguishability in cap three. These are independent hypotheses. The branch cannot simply be imported into its cap-20 tape.