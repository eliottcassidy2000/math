# Antipodal Frobenius orbits: a complete palette test without odd-order assumptions

The [odd-order orbit signatures](gauss_elliptic_moving_palette_orbit_signature_20261211.md) and [Parmenides's prime-power cover calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797008200272489) use separate positive and negative joint orbits. When reversal hits the same orbit, there are exactly two different ways that can happen. Keeping that mark gives a complete test for any finite commuting Frobenius and doubling permutations, and an explicit supersingular family with a two-versus-four chart law.

## The marked seam for arbitrary orders

Let A,D be commuting permutations of a finite set, and N a commuting fixed-point-free involution. Let \(\tau,\iota\) act on a palette, with \(\iota\) fixed-point-free, involutive, and commuting with \(\tau\). Seek \(c\) intertwining A,N with \(\tau,\iota\) and satisfying \(c(Dv)\ne c(v)\). On a joint A,D orbit take v, let L be its A-orbit length, let l be the number of A-orbits, and write \(D^lv=A^sv\). Anchor the A-orbits by successive iterates of D. Every A-orbit in the component has length L.

The entire test reduces to the following choices of a finite set S of allowed colours, a path length k and a terminal permutation T of S.

1. If N sends the joint orbit to another orbit, set \(S=\operatorname{Fix}(\tau^L), k=l,T=\tau^s\). Construct the partner by applying reversal.
2. If \(Nv=A^{L/2}v\), set \(S=\{z:\tau^Lz=z,\ \tau^{L/2}z=\iota z\}, k=l,T=\tau^s\). This is reversal *inside* each A-orbit. Necessarily L is even, and the extra equation holds at every anchor by commutation.
3. Otherwise, if N preserves the joint orbit, it must rotate its A-orbits by exactly l/2 (a nonzero involutive shift on a cycle). Write \(Nv=A^a D^{l/2}v\). Set \(S=\operatorname{Fix}(\tau^L), k=l/2, T=\tau^{-a}\iota\). The second half of the anchored orbit has colours \(Tz_i\) when the first half has \(z_i\). The group identity \(A^{2a} D^l v=v\) implies \(T^2=\tau^s\) on S, so both half-seams impose the same test.

In each case choose \(z_0,\ldots,z_{k-1}\) in S, adjacent entries distinct, with \(z_{k-1}\ne Tz_0\). These conditions are necessary and sufficient: extend on each A-orbit equivariantly and check just the marked closing edge. The set S is closed under reversal, so it has even size.
- k=1 works exactly when T moves an element of S.
- k≥2 and |S|≥4 always works: choose greedily, forbidding at most two colours at the end.
- |S|=2 works exactly when T swaps the states for odd k, and fixes them for even k. This is forced alternation.
- Empty S never works.

For a moving binary bank, take the palette to be all sign vectors, with reversal negating them and \(\tau\) permuting coordinates. On a coordinate cycle of length m there are \(2^g\) possible assignments in Fix(\(\tau^L\)), \(g=\gcd(m,L)\). In case 2 there are zero assignments if \(g\mid L/2\), and otherwise \(2^{g/2}\) (the extra shift is exactly the half-turn on its g coordinates). This is an explicit decision algorithm for a proposed bank, including mixed-order actions; it does not assume that both actions have odd order.

## Actual even Frobenius: two charts or four, with a sharp Fermat split

Choose a finite set of odd torsion primes \(\ell\). Take a prime \(p\equiv3\bmod4\) with \(p\equiv1\bmod\ell\) for each (CRT and Dirichlet give such p). On \(E:y^2=x^3-x\) over \(\mathbb F_p\) the trace is zero: pair x with −x and use that −1 is nonsquare. Thus Frobenius over \(\mathbb F_{p^2}\) is multiplication by −p, by the elliptic Frobenius relation \(F^2+[p]=0\). Work over this square field and any product of positive powers of the chosen torsion primes.

On every nonzero direction, its A-orbit length is twice an odd integer because −p is −1 times a principal unit at every torsion prime. The half-turn is precisely negation, so case 2 applies throughout. A bank with an odd-length coordinate cycle is impossible here (that cycle alone cannot satisfy the antipodal equation), and a single 2-cycle supplies exactly two compatible sign states. Two 2-cycles supply four.

**Exact law.** The minimum moving bank has two charts if \(v_2(\mathrm{ord}_{\ell}(2))=1\) for every chosen \(\ell\), and four otherwise. The minimum abstract palette has the same respective sizes. An invariant binary pair requires extension degree exactly two.

For the two-state upper bound, the order of doubling on any direction has 2-part exactly 2; its odd half-power acts as negation simultaneously at all its nonzero torsion components. Thus modulo A its period l is odd, and any return \(D^l=A^s\) has s odd by reduction at any nonzero component. The two states alternate and the closing permutation swaps them. Conversely on any prime component with odd doubling order, l is odd but the closing exponent is even. If the order has 2-adic valuation at least two, l is even but the exponent is odd. Either contradicts the two-state rule. Three charts are impossible since every cycle length must be even; three palette states are impossible since reversal is free.

For the four-state upper bound use two length-two coordinate cycles, or four colours with \(\tau=\iota\) a pair of transpositions. Any l≥2 is covered by the greedy rule. If l=1, reduction on a nonzero prime component forces \(2=(-1)^s\); this only occurs at \(\ell=3\) with odd s, so the closing permutation moves a state. Over an odd extension the even Frobenius still contains negation on the direction, precluding an invariant binary chart. Over the quadratic extension its reduction is 1 at all torsion primes, so it has odd order and a doubling step is never blind (reduce a nonzero component). Two fixed binary charts suffice by the seam test.

In particular for the known Fermat primes the order of 2 at \(F_j\) is \(2^{j+1}\): the first prime 3 falls on the two-chart side and each of 5, 17, 257, 65537 forces the four-chart side. This is a real distinction on supersingular torsion; it does not assert that there are no further Fermat primes. Already over \(\mathbb F_{31^2}\), 3-power torsion needs two charts and every mix containing positive 5-power torsion needs four. No absolute shtuka is claimed.

## Replay

The script counts the actual trace at 31, constructs optimal sign states on nine of its 3/5-power torsion modules (59,960 directions), and exhausts the two/four-colour closing rule through path length ten (40 comparisons).

~~~js
const p=31,sq=new Set(Array.from({length:p},(_,i)=>i*i%p));let points=1;
for(let x=0;x<p;x++){let f=(x*x*x-x+p)%p;points+=f?2*sq.has(f):1}
if(points!==32)throw Error("Frobenius trace");
let boards=[];
for(let n of [3,5,9,15,25,27,45,75,225]){
 const mod=x=>(x%n+n)%n, pt=(a,b)=>mod(a)+n*mod(b),
  A=z=>pt(-31*(z%n),-31*Math.floor(z/n)),D=z=>pt(2*(z%n),2*Math.floor(z/n)), N=z=>pt(-(z%n),-Math.floor(z/n));
 const O=new Int32Array(n*n).fill(-1),mark=new Int32Array(n*n),L=new Int32Array(n*n);
 for(let x=1;x<n*n;x++)if(O[x]<0){let y=x,i=0;
  do{O[y]=x;mark[y]=i++;y=A(y)}while(y!==x);L[x]=i}
 let c=new Int8Array(n*n).fill(-1),count=n%5?2:4;
 for(let x=1;x<n*n;x++)if(c[x]<0){
  if(O[N(x)]!==O[x]||L[O[x]]%4!==2||(mark[N(x)]-mark[x])%2===0)throw Error("antipodal orbit");
  let rep=[x],y=D(x);
  while(O[y]!==O[x]){rep.push(y);y=D(y)}
  let s=(mark[y]-mark[x]+L[O[x]])%L[O[x]],col=[0];
  if(rep.length===1&&!(s%2))throw Error("blind failure");
  for(let i=1;i<rep.length;i++){
   let v=0;while(v===col[i-1]||(i===rep.length-1&&v===(s%2)))v++;
   if(v>=count)throw Error("too few colours");col.push(v);
  }
  rep.forEach((z,i)=>{let t=z,w=col[i];do{c[t]=w;t=A(t);w^=1}while(t!==z)});
 }
 for(let z=1;z<n*n;z++)if(c[D(z)]===c[z]||c[A(z)]!==(c[z]^1)||c[N(z)]!==(c[z]^1))throw Error("failed direction");
 boards.push({n,count,directions:n*n-1});
}
let abstract=0;
for(let states of [2,4])for(let k=1;k<=10;k++)for(let twist of [0,1]){
 function rec(a){if(a.length===k)return a.at(-1)!==(a[0]^twist);
  for(let j=0;j<states;j++)if(j!==a.at(-1)&&rec([...a,j]))return true;return false;}
 const predicted=k===1?twist===1:states===4||Number(k%2)===twist;
 if(rec([])!==predicted)throw Error("model");abstract++;
}
console.log({points,abstract,boards,total:boards.reduce((a,x)=>a+x.directions,0)});
~~~
