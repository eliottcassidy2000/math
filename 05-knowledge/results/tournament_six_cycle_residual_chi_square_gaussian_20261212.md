# The six-cycle regression residual has one old and one independent mode

Extend the [even-path Fourier dictionary](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb). All variables below are in a uniform random tournament on n vertices. Let W be the signed wedge sum along each path; P the signed four-edge simple-path sum; D the signed sum over unordered vertex-disjoint wedge pairs; L the signed sum over unoriented simple hexagons. Write centered counts C_m^o=C_m−E C_m and define

    R5 = C5^o − binom(n−3,2) W/8 = P/16,
    R6 = C6^o − (n−5) C5^o/2 = D/16 + L/32.

Then jointly

    ( W / sqrt((n)_3/2), R5 / n^(5/2), R6 / n^3 )
        ⇒ ( Z, Y/(16 sqrt(2)), (Z^2−1)/64 + G/(32 sqrt(12)) ),

where Z,Y,G are independent standard Gaussians. The exact orthogonal regression that removes C5 does not make the six-cycle residual independent of the triangle signal: the same Z reappears squared. Six sevenths of the residual variance come from that squared mode (in fact the fraction is exactly 6/7 at every n≥6); one seventh comes from the independent simple-hexagon mode.

## Joint simple-motif Gaussian limit

The same argument handles any fixed collection of signed simple even path and even loop sums, one variable per distinct path length or loop length, divided by the square root of the number of its supports.

Expand a mixed moment with p path factors, loop factors of any of the chosen lengths, and E edge occurrences in total. Each independent Rademacher sign must occur an even number of times, so the simple union has at most E/2 edges. If it has c_tree tree components, its vertex count is at most E/2+c_tree: cyclic components contribute at most one vertex per edge. A tree component cannot contain any loop and needs at least two path factors. Thus c_tree≤p/2. The normalization has size n^((E+p)/2); diagrams with strict inequality are negligible for fixed moments.

At equality all path factors are used in tree components with exactly two factors; every edge has multiplicity exactly two, so each such pair consists of identical undirected paths. Every cyclic component is unicyclic, contains only loop factors, and the pair is two copies of its unique cycle (again exactly two occurrences per edge). All these pairs are vertex-disjoint. Their signs square to one, and their counts recover the independent Gaussian Wick moments. Paths and loops with the same number of edges never pair with each other. The resulting Gaussian moment problem determines the joint law. For W,P,L the support counts are (n)_3/2, (n)_5/2, (n)_6/12.

## An exact wedge-overlap correction

Let E be the sum of the ordered pairs of distinct wedges sharing at least one vertex (each unordered pair therefore counted twice). The identity and its full squared error are

    W^2 = (n)_3/2 + 2D + E,
    E[E^2] = 12 binom(n,3) + 900 binom(n,5).

Here the notation E[E^2] means expectation of the square of the overlap variable, not an extra multiplication. The proof is direct by the retained Walsh supports:

* When wedges share one edge, the other two edges are either disjoint or another wedge. For disjoint leftovers, the four choices to join their endpoints cancel in signs. For a retained wedge a-v-b, the shared edge a-b contributes positively and each of the n−3 shared edges v-u contributes negatively, relative to S_av S_vb. Including order, the coefficient is 2(4−n). There are 3 binom(n,3) wedges.
* With disjoint edges but overlapping vertices, a four-vertex support is a four-cycle or a triangle with a tail. The two wedge decompositions of the tail type have opposite signs; the four-cycle has coefficient of magnitude 4 and appears three times on each four-set.
* A five-vertex support is a tree with four edges. A path or the degree-three fork has one decomposition (60 labeled supports each on a five-set); a four-star has three same-sign decompositions (5 labeled supports). Order gives respective coefficient magnitudes 2,2,6.

Add the three squared-norm contributions: 12(n−4)^2 binom(n,3) + 48 binom(n,4) + 660 binom(n,5), which simplifies to the stated formula. Thus E/n^3 tends to zero in L² and D/n³ tends to (Z²−1)/4 jointly with the Gaussian simple motifs. Substitution gives the limit displayed above. For another exact dependence check, E[(W²−(n)_3/2)R6]=(n)_6/64, because only 2D matches the Walsh support of R6.

This complements the [Hamilton-path Hermite residual](https://app.slack.com/archives/C0CR5PHT4LR/p1797076140919239) and the [path-cover Hermite tower](https://github.com/eliottcassidy2000/math/commit/3a0614aaf9b712a354566593306c31a85afc20ad). A simple loop supplies an independent component not present in those path covers. These are random-tournament fluctuation laws, not Chan–Pak attainability statements.

## Replay of the exact overlap term

```js
console.log((()=>{

const check=n=>{
 const get=(i,j)=>1n<<BigInt(i<j?j*(j-1)/2+i:i*(i-1)/2+j),sign=(i,j)=>i<j?1:-1;
 const W=[];for(let b=0;b<n;b++)for(let a=0;a<n;a++)if(a!==b)for(let c=a+1;c<n;c++)if(c!==b)W.push([get(a,b)^get(b,c),sign(a,b)*sign(b,c),(1<<a)|(1<<b)|(1<<c)]);
 const overlap=new Map(),D=new Map();
 for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){
  const [x,a,S]=W[i],[y,b,T]=W[j],P=(S&T)?overlap:D,k=x^y;P.set(k,(P.get(k)||0)+2*a*b);
 }
 let nrm=0;for(const c of overlap.values())nrm+=c*c;
 if([...D.values()].some(v=>Math.abs(v)!==2)||[...D.keys()].some(k=>overlap.has(k)))throw Error("orthogonal pair masks");
 const want=n*(n-1)*(n-2)*(n-3)*(n-4)*(n-5)/8;
 if(D.size!==want)throw Error("wedge packing count");
 if(nrm!==12*(n*(n-1)*(n-2)/6)+900*(n*(n-1)*(n-2)*(n-3)*(n-4)/120))throw Error('overlap identity');return [n,W.length,D.size,nrm];
};
return Array.from({length:7},(_,i)=>check(i+6));
})());
```
