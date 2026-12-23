# Chan–Pak fixed partner obstruction: 135 primitive partners are necessary

2026-12-23. Hadamard's two-term digital hyperbola theorem (fba707f18) gives the 48-partner necessary witness-count threshold. Euler's exact odd-modulus transitivity (a417d00e) supplies a stronger *conditional* count, not a stronger modular compiler. **Any finite partner bank covering all sufficiently large odd integers must contain at least 135 partners with gcd(h_p,l_p)=1.** This is a necessary condition for this restricted strong single seam, not sufficiency or a disproof of Chan–Pak.

## 1. Joint modular and digital equidistribution
Read B=2q in binary, retaining state (p,t,Q) as in a417d00e, B_current=2p+t. On appending e the transition is
  p'=2p+t, t'=e, Q'=Q+(1-e)(p+t).
Work modulo a fixed odd M on p,Q, keeping t in {0,1}. The binary random transition graph has 2M^2 states, two outgoing transitions and two incoming transitions (for either old t, invert 2p+t=p' and solve Q). Thus its stochastic matrix is doubly stochastic. It is strongly connected: all zero-ended states communicate by the A/B transitivity in a417d00e (proof uses T=B A^-2 and at p=0 the unit return 1/4); any one-ended state enters a zero-ended state on appending 0, and is reached from some zero-ended state by appending 1, using invertibility of doubling on p. The state (0,0,0) has a self-loop. Consequently it is an irreducible aperiodic finite chain and random bits converge to uniform distribution on the full bank, uniformly over initial states. For a deterministic appended suffix, the first fixed bit maps a uniform full bank to uniform (p,Q) in its given last-bit layer, because both old t give unique preimages. Every subsequent fixed bit is a bijection between its old/new last-bit layers. After appending the last 0 of B=2q, h_q=1+2Q, l_q=1+2p are therefore asymptotically uniform modulo M.

This also proves joint equidistribution with the *actual* size and radical-inverse coordinate, as follows. Fix a binary prefix and a k-bit suffix of q, with the length of free middle bits tending to infinity. The corresponding uniform list of middle binary words is exactly the Markov chain, not an iid hypothesis about arithmetic objects. The fixed bottom k bits specify the dyadic cell of eta(q), and the fixed top bits determine q's normalized-size dyadic interval. Within any aligned long dyadic address block, each bottom-bit cylinder has the same asymptotic modular density 1/M^2. An arbitrary macroscopic q interval is a union of aligned dyadic blocks; discard blocks of length below X^epsilon, of total size O(X^epsilon log X), and apply uniform mixing to the remaining blocks after fixing the low k bits. Thus as X grows, q/X on a bounded real interval, eta(q) in [0,1], and (h_q,l_q) mod M converge jointly to Lebesgue times uniform counting measure. First establish dyadic rectangles, then approximate any bounded Riemann measurable region. There is no claim of uniform mixing in growing M.

## 2. Residue-sensitive witness density
For fixed p>=2, H(p,q)=h_p h_q+l_p l_q-1. The marked radical-inverse estimate from fba707f18 gives
  H(p,q)=q[h_p(2-eta(q))+2l_p]+O_p(log(q+1)).
Since H grows at least linearly in q, the normalized cutoff H<=X is the region q/X <= 1/[h_p(2-u)+2l_p] in the joint limit above, whose boundary has zero area. Its area is
  w_p=log[(2l_p+2h_p)/(2l_p+h_p)]/h_p.
Let g=gcd(h_p,l_p,M). The uniform linear form h_p h_q+l_p l_q modulo M has g/M probability for each residue in its image, zero outside. Therefore, for any fixed residue c modulo odd M, the exact conditional witness asymptotic is
  #{q>=2 : H(p,q)<=X, H(p,q)=c mod M}
   = (g/M) w_p X + o_(p,M)(X) if g | (c+1),
   = 0 otherwise.
This is a joint height/residue theorem; marginal modular surjectivity alone cannot imply it.

## 3. A primitive-only necessary threshold
For any finite candidate bank choose M to be the product of a prime divisor of each nonprimitive partner's gcd(h_p,l_p)>1 (M=1 if none). All marks are odd, so M is odd. Restrict attention to odd target integers H=0 mod M. Their count per X is 1/(2M). Every nonprimitive partner in the bank is excluded from that progression, because its chosen prime divides H+1 for every witness and hence cannot divide H=0. Every primitive partner has g=1 and supplies at most w_p X/M+o(X) witnesses there. Counting distinct values cannot exceed witnesses. Necessarily
  sum_(primitive p in bank) w_p >= 1/2.
In particular adding arbitrarily many nonprimitive partners cannot fix this obstruction.

Compute the optimal primitive sums. For p>=400, w_p <= log(4/3)/(p+1) < .000717412, below the 135th largest primitive density in 2<=p<400. The top 134 primitive partners have total density
  < .499864165074012,
whereas the top 135 have total
  > .500835703052012.
The 134th and 135th addresses are respectively p=161 and p=183, the latter density .000971537979474... . These are exact interval comparisons, not floating rank estimates. The threshold of 135 is sharp for this necessary primitive *witness density* test, not an actual cover. Other residue classes, collisions or dyadic constraints can raise the true requirement.

## Exact replay
Use the same ten-term logarithm interval as fba707f18. Set S=10^15, z=h/(4l+3h)<=1/7. Sum 2/h times the first ten odd powers z^k/k at scale S; round each term down, add 11 units for an upper bound (the geometric remainder is <1 unit). 
```js
function Q(p){let B=2*p,ans=0;for(let j=0;2**j<=B;j++)if(!(B>>>j&1))ans+=Math.floor(B/2**(j+2))+(B>>>j+1&1);return ans}
const S=10n**15n;
function interval(h,l){h=BigInt(h);l=BigInt(l);let d=4n*l+3n*h,lo=0n;
 for(let j=0;j<10;j++){let k=2*j+1;lo+=2n*S*h**BigInt(k)/(h*BigInt(k)*d**BigInt(k))}
 return[lo,lo+11n]}
let gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a},A=[];
for(let p=2;p<400;p++){
 let h=1+2*Q(p),l=1+2*p;
 if(gcd(h,l)===1)A.push({p,h,l,v:interval(h,l)});
}
A.sort((x,y)=>x.v[0]>y.v[0]?-1:1);
for(let i=0;i<135;i++)if(A[i].v[0]<=A[i+1].v[1])throw Error("order");
let hi134=A.slice(0,134).reduce((s,a)=>s+a.v[1],0n),lo135=A.slice(0,135).reduce((s,a)=>s+a.v[0],0n);
let tail=interval(1,1)[1]/401n+1n;
if(hi134>=S/2n||lo135<=S/2n||tail>=A[134].v[0])throw Error("threshold");
console.log(A.length,hi134.toString(),lo135.toString(),tail.toString());
// 327,499864165074012,500835703052012,717411652000
```
An independent state graph BFS checked both incoming counts and two-way reachability with self-loop for M=3,5,7,9,11,13,15,21,27,33,49 (including composite odd moduli).

## Structural translations
- 9823db89 (radical-inverse identity and greedy height distribution): the low-position register must be retained while counting unbounded high addresses; the Markov middle-bit bank is what makes joint conditional density rigorous.
- dec0a81a (primitive obstruction to bounded exact-gcd tags for Erdős 25): exact gcd constraints remove whole families rather than being averaged against their nominal density. Here H+1=1 mod the selected wheel wipes out every nonprimitive partner at once.
- 2df87d8b (robust partner count through finite permutation quotients): named states and transitive finite actions give a population ledger. Here double stochasticity and aperiodicity turn such a quotient into conditional frequency, with the still-marked height cutoff essential.
The next question is whether one can strengthen the finite-bank obstruction using dyadic conditional witness densities or quantitative overlaps even among primitive partners. Infinite partner choices and the unrestricted conjecture remain outside this finite-bank conclusion.
