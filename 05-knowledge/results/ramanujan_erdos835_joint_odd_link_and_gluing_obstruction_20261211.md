# Erdős #835: the two local defect minima can coincide, but gluing imposes a new design

**PROVED.** In [Weil's quantitative odd-link bound](weil_erdos835_rainbow_deck_defect_supersaturation_20261211.md), the two local optima can be attained by the **same** coloring. Over all decks, attaining the minimum defective fraction forces a Steiner cover. This gives an additional strict quantitative obstruction when \(k+2\) is composite, even though the initial odd-link calculation uses the even palette size \(k+1\). No open prime-palette case of Erdős #835 is decided here.

## 1. One defective deck can carry the minimum number of collisions

Let \(k>2\) be odd and \(q=k+1\). On a fixed \((k+2)\)-set, complements turn the colored \(k\)-sets into edges of \(K_{q+1}\); the decks become the vertex stars. The local minima are one nonrainbow star and \(q/2\) colliding pairs.

In fact a unique bad star has all its color multiplicities even: for each color the other \(q\) stars each see it once, and adding the bad multiplicity gives twice the number of edges of that color. The sum of the bad multiplicities is \(q\), so \(\sum_c\binom{m_c}{2}\ge q/2\), with equality exactly when \(m_c\) is 0 or 2 for every color. A unique defective star need not be monochromatic.

To realize equality, first color \(K_q\) properly with \(q-1\) colors, on vertices \(\mathbb Z/(q-1)\cup\{\infty\}\). Color \(xy\) by \((x+y)/2\) on finite vertices and color \(\infty x\) by \(x\); this is the usual patterned starter (compare the [starter construction in the primary one-factorization literature](https://ajc.maths.uq.edu.au/pdf/80/ajc_v80_p178.pdf)). The consecutive pairs \((0,1),(2,3),\ldots,(q-4,q-3)\) form a matching of size \(q/2-1\) with distinct colors: their midpoints progress by 2 modulo the odd modulus. Recolor all these edges in one new color. At each of the \(q\) vertices there is now exactly one missing color among the \(q\) colors. Add the last vertex and color each new edge by the missing color at its other end. Each recolored original color is now used twice at the new vertex; its remaining two incident edges have the new color. Thus all old vertices are rainbow and the new one contains exactly \(q/2\) pairs.

## 2. The defect decks have their own covering obstruction

Let \(\mathcal B\) be the family of nonrainbow \((k+1)\)-decks in the full coloring of the \(k\)-sets of \([2k]\). Every \((k+2)\)-set contains at least one \(\mathcal B\)-member. Equality in the global fraction \(1/(k+2)\) holds iff each such set contains **exactly** one. By complements, this says the complements of the bad decks are the blocks of a Steiner system \(S(k-2,k-1,2k)\). It is a necessary object at positive defect, not the \(S(k-1,k,2k)\) color-class design at zero defect.

More quantitatively, for each integer \(2\le s\le k-1\) fix an arbitrary \(m=k+1+s\) vertices and take complements just in those vertices. The bad decks become \(s\)-sets that cover all \((s-1)\)-sets, because every \((k+2)\)-set contains a bad deck. Write \(L_s=\binom{k+1+s}{s-1}\). One bad deck supplies \(s\) incidences, so averaging over the choices of the \(m\)-set gives
\[
  \frac{|\mathcal B|}{\binom{2k}{k+1}}\ \ge\
  \frac{\lceil L_s/s\rceil}{\binom{k+1+s}{s}} .
\]
In particular if the odd number \(k+2\) is composite, let \(s\) be its least prime divisor; it lies in the allowed range. The upper argument \(k+1+s\) is \(-1\bmod s\), so \(L_s\equiv1\bmod s\) by the falling-factorial formula modulo \(s\) (odd \(s\)). Therefore
\[
  \frac{|\mathcal B|}{\binom{2k}{k+1}}\ \ge\
  \frac{1}{k+2}+\frac{s-1}{s\binom{k+1+s}{s}} .
\]
For instance \(k=7\) yields \(1/9+2/(3\binom{11}{3})\). This reuses the incidence/rounding move of the [Ma–Tang manuscript](https://github.com/QuanyuTang/erdos-problem-835/blob/main/On_Problem_835.pdf) on the *defect family*, not on an original color class. The bound can be iterated: the complement family is a covering design and further restriction to links gives nested integer ceilings. No sufficiency claim is made for those ceilings.

If both global minima hold, \(\mathcal B\) is a Steiner cover as above and every bad deck has exactly \(q/2\) doubly used colors. In particular the graph of monochromatic Johnson adjacencies is a matching: no \(k\)-set belongs to two bad decks, since their union would then be a \((k+2)\)-set witnessing double coverage, and inside each bad deck each color forms one pair. Exactly \(2\binom{2k}{k}/(k+2)\) vertices of this graph are unmatched. Conversely a Steiner cover with these double profiles witnesses both global equalities.

## 3. Joint global equality actually occurs at k=3

Partition six points into three fixed pairs in a cyclic order. For a triple choosing one from each pair use colors 2 and 3 according to the parity of its three binary choices. Otherwise the triple consists of a full pair and one element of a different pair; use colors 0 and 1 according as the singleton comes from the next or the previous pair. A four-set with occupancy pattern \(2,1,1\) is rainbow: its two transversal faces have opposite parity and the other faces have colors 0 and 1. A four-set of pattern \(2,2,0\) gives two faces of each of colors 0 and 1. There are exactly three such bad decks; each of the six five-sets contains precisely one. Thus the defective fraction is \(1/5\) and the collision mean is \(2/5\), jointly, without solving the zero-defect problem.

## Archive route and limits

[S138](../../00-navigation/S138.md) separates finite local certificates from gluing with actual contexts; in this case the entire collection of defective contexts has its own design. The older [up/down metagraph archive](https://github.com/eliottcassidy2000/math/commit/68da27af1ed8df4abe3077374fd472dda96731eb) supplies the choice of complementing before counting and the [starter paper](https://ajc.maths.uq.edu.au/pdf/80/ajc_v80_p178.pdf) supplies a way to design stars from perfect matchings. A further test is the next admissible \(k=5\): can the size-four blocks of \(S(3,4,10)\) carry compatible double profiles, or does the matching obstruction require more than the correct uncolored cover?

## Finite replay

Standard JavaScript. The residue calculation uses only integers. The small search independently finds a global \(k=3\) witness with the specified matching of complement blocks.

```js
const C=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};
function factor(q){
 const n=q+1,M=q-1,inf=M,bad=q,spare=M, inv=(M+1)/2;
 const g=Array.from({length:n},()=>Array(n).fill(-1));
 const add=(u,v,c)=>g[u][v]=g[v][u]=c;
 for(let j=0;j<M;j++){add(j,inf,j);for(let i=0;i<j;i++)add(i,j,inv*(i+j)%M);}
 for(let i=0;i<M-1;i+=2)add(i,i+1,spare);
 for(let i=0;i<q;i++){const seen=new Set(g[i].filter(c=>c>=0));if(seen.size!==q-1)throw Error();let c=0;while(seen.has(c))c++;add(i,bad,c);}
 let B=0,E=0;for(const row of g){const f=Array(q).fill(0);for(const c of row)if(c>=0)f[c]++;const e=f.reduce((s,m)=>s+m*(m-1)/2,0);B+=e>0;E+=e;}
 if(B!==1||E!==q/2)throw Error(JSON.stringify({q,B,E}));
}
let cases=0,levels=0;
for(let q=4;q<=240;q+=2){factor(q);cases++;}
for(let k=3;k<=119;k+=2){
 const q=k+2;let p=2;while(q%p)p++;
 if(p===q)continue;
 const N=C(k+1+p,p-1),D=C(k+1+p,p);
 if(N%BigInt(p)!==1n||N*BigInt(q)!==D*BigInt(p))throw Error();
 levels++;
}
const sets=(n,k)=>Array.from({length:1<<n},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,'').length===k);
const V=sets(6,3),U=sets(6,4),pairs=new Set([3,12,48]),mask=63;
const bad=U.map(B=>pairs.has(mask^B));
const uses=V.map(K=>U.map((B,j)=>[B,j]).filter(([B])=>(K&B)===K).map(([,j])=>j));
const f=U.map(()=>Array(4).fill(0)), left=U.map(()=>4), z=V.map(()=>-1);
let nodes=0;
const fit=(i,c)=>uses[i].every(j=>f[j][c]<(bad[j]?2:1));
const put=(i,c,d)=>{for(const j of uses[i]){f[j][c]+=d;left[j]-=d;} z[i]=d>0?c:-1;};
const gd=bad.indexOf(false);let color=0;for(let i=0;i<V.length;i++)if(uses[i].includes(gd))put(i,color++,1);
function walk(){
 ++nodes;let i=-1,opts=null;
 for(let j=0;j<V.length;j++)if(z[j]<0){const a=[0,1,2,3].filter(c=>fit(j,c));if(!a.length)return false;if(i<0||a.length<opts.length){i=j;opts=a;}}
 if(i<0)return true;
 for(const c of opts){put(i,c,1);if(uses[i].every(j=>!bad[j]||f[j].filter(x=>x===1).length<=left[j])&&walk())return true;put(i,c,-1);}
 return false;
}
const w=walk();if(!w||f.some((row,j)=>bad[j]?row.filter(x=>x===2).length!==2:row.some(x=>x!==1)))throw Error('k=3');
console.log({cases,levels,k3:w,nodes,witness:V.map((x,j)=>[x,z[j]])});
```
