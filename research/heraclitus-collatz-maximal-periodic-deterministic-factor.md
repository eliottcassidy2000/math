# No eventually periodic mark can distinguish Collatz tower stages

This is an obstruction to a *class* of proposed actual-automorphism encodings, not a proof of Collatz or a no-loop theorem. It classifies the finite deterministic factors carried by an arithmetic-periodic readout, including all ordinary and signed one-eighth-table residue marks if only a bounded inventory of residues is kept.

## The maximal residue factor

Let a be a positive odd integer and b a nonzero odd integer. On sufficiently large positive inputs use the shortcut map T with even branch n/2 and odd branch (a n+b)/2. Fix an integer M≥1. A readout F may be any function of n mod M on a tail, taking values in any set of states; require F(T(n))=B(F(n)) there for a single deterministic transition B. Ignore any finite prefix.

Let d be obtained from gcd(M,|b|) by removing every prime power with prime dividing 2a. Then the largest such factor is

    n ↦ the orbit of n mod d under multiplication by a.

On these orbits the transition is multiplication by the inverse of 2. Every other allowed readout factors through this one. In particular *both* 3n+1 and 3n−1 have only a constant factor, for every fixed modulus M. This conclusion holds whether or not the target dynamics is invertible on its full state space.

### Proof

Let F denote its periodic extension, and let m be its least period, so m divides M. The even branch implies F(n)=B(F(2n)); by choosing arbitrarily large representatives, every identity can be written on the periodic extension. If m is even, 2n and 2(n+m/2) are congruent, hence m/2 would be a period. So m is odd. Doubling permutes residues, and B on the finite image is surjective by the even branch, hence bijective. Write B⁻¹ there. Thus F(2n)=B⁻¹F(n).

Because m is odd, every residue has arbitrarily large odd representatives as well. For such representatives, the odd branch and the doubling identity give F(an+b)=F(n), now for all n by periodicity. If a prime p divides a and m, then an+b and a(n+m/p)+b give equal residues, again contradicting minimality. Hence gcd(a,m)=1.

The two routes to the neighboring forms yield

    F(2an+b)=F(2n)=B⁻¹F(n)=F(2an+2b).

Since 2a is a unit mod m, this makes b a period. Thus m divides d. Modulo d, F is invariant under x↦ax+b=ax, so it is constant on the stated orbits. Conversely 2⁻¹ acts on those orbits and both branches give the same action there. This proves maximality. The proof also works when a finite set of terminal vertices is made absorbing.

For a nontrivial example, a=3,b=5,M=40 gives d=5. The maximal state differentiates zero mod 5 from nonzero mod 5; it still has no nontrivial cycle. If a=1,b=7,M=7, all seven residues survive, and division by two cycles the nonzero sheets in two triples. This records a factor period, not any assertion that the original positive dynamics has an orbit of that period.

## Consequences for the proposed bridge

If G(n) is a finite group type, and its isomorphism type eventually depends only on n modulo a fixed M, then Aut(G(n))≅G(T(n)) **forces it eventually constant** on either signed Collatz rail. The same applies to arbitrary deterministic states, not just groups; allowing finite nonperiodic prefixes does not help. An encoding must use arithmetic information at unbounded scale or relax the fixed one-step deterministic rule. In particular a growing modulus, an observer with nonperiodic memory, or variable iteration times is not ruled out here. Excluding nontrivial Collatz cycles alone would not exclude a divergent trajectory.

The linked [Hajiaghayi–Yun preprint, v2, §§3–4](https://arxiv.org/html/2612.22610v2#S4) is on Group Steiner Tree and directed approximations, not a proposed theorem about group automorphisms. Its undirected search retains endpoint names, interval budgets and the set of groups already hit; coverage is preserved by a controlled shift of the comparison tour. That is a useful analogy for why a compressed state must keep its marks, not a transfer of its approximation bound. On the group side, [Hamkins](https://arxiv.org/abs/math/9808014) explicitly distinguishes the canonical limit from equality of abstract group types: the order-eight dihedral group repeats abstractly yet its map loses its center, and its transfinite tower terminates. That example is a self-loop, not an example of abstract period greater than one.

## Independent finite replay of the maximality statement

For representatives n=i and i+M one sees every possible output residue from input i; adding 2M preserves input and output residues. First identify these paired outputs. Iteratively require equal inputs to have equal outputs. This computes the finest deterministic quotient without using the claimed maximum formula. The script compares both partitions in 6,656 instances.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0;
for(let a=1;a<=15;a+=2)for(let b=1;b<=25;b+=2)for(let m=1;m<=64;m++){
  let d=gcd(m,b),g;while((g=gcd(d,2*a))>1)d/=g;
  const expected=Array.from({length:d},(_,i)=>{let j=i,r=i;do{j=(a*j)%d;r=Math.min(r,j);}while(j!==i);return r;});
  const next=n=>(n%2 ? (a*n+b)/2 : n/2)%m;
  const target=Array.from({length:m},(_,i)=>[next(i),next(i+m)]);
  const p=Array.from({length:m},(_,i)=>i);
  const root=x=>p[x]===x?x:p[x]=root(p[x]);
  const join=(x,y)=>{x=root(x);y=root(y);if(x===y)return false;p[x]=y;return true;};
  for(const [x,y] of target)join(x,y);
  let changed;do{changed=false;for(let i=0;i<m;i++)for(let j=0;j<i;j++)
    if(root(i)===root(j))changed=join(target[i][0],target[j][0])||changed;
  }while(changed);
  for(let i=0;i<m;i++)for(let j=0;j<i;j++)
    if((root(i)===root(j))!==(expected[i%d]===expected[j%d]))throw Error([a,b,m,i,j]);
  checks++;
}
console.log(checks);
```
