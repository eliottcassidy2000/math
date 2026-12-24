# The seventh trace correction uses only vertex and pair incidence banks

For any tournament, let c_j be the number of directed simple j-cycles up to rotation, and c_j(U) the number containing a named vertex set U. Then
```
tr(A⁷) − 7c₇ = 7 [ Σ_v c₃(v)c₄(v)
                    − Σ_{u<v} c₃({u,v})c₄({u,v})
                    + 2c₄ ].
```
So the triangle–quadrangle repeat correction is determined by two named incidence banks and the scalar c₄. The pair bank includes nonadjacent pairs on a quadrangle; replacing it by shared directed-edge counts would not be the same read.

## Count the cyclic walk with a marked repeated vertex

A directed closed walk in a tournament has no nontrivial closed part of length one or two. At length seven, split a nonsimple cyclic walk at the two occurrences of any repeated vertex. No vertex can occur three times, since that would give three closed parts of length at least three. The two parts have lengths 3 and 4; each part is simple because a nonsimple closed part would already need length at least six. Thus a cyclic walk with a marked repeated vertex is equivalent to a directed triangle, a directed quadrangle and a marked common vertex, by concatenating the two cycles at that vertex. Starting with the other part just rotates the same cyclic word.

If there are r repeated vertices in the walk, the two cycles share exactly r vertices. Both sides of the correspondence have multiplicity r over the unmarked object. Comparing separately for each r shows that the number of nonsimple cyclic walks equals the number of intersecting triangle–quadrangle pairs, **unweighted** by their intersection size. The decomposed pair itself need not be unique without the mark. No cyclic word of length seven has a nontrivial rotation stabilizer (seven is prime and a constant word would use a loop), so each contributes seven to the trace.

Inclusion–exclusion on the common vertices gives the single-vertex product sum minus the pair product sum plus the triple product sum. Every directed quadrangle has exactly two directed triangles on its four supporting vertices: along each diagonal its orientation selects exactly one of the two consecutive directed two-step routes it closes. Hence the entire triple sum is 2c₄, and there is no need for a named triple bank.

## The next trace, for comparison

The same marked-cut argument gives
`tr(A⁸)−8c₈ = 4c₄ + 8(I₃₅+I₄₄)`,
where I₃₅ counts intersecting triangle–pentagon pairs and I₄₄ counts unordered pairs of **distinct** intersecting directed quadrangles. Split at repeated vertices into 3+5 or 4+4; the type of the split can change with the mark, but summing the two pair families before canceling common-vertex multiplicity is exact. The only non-simple nonprimitive cyclic words at eight are doubled directed quadrangles; their four rootings give 4c₄. This does not claim an equally small incidence bank for length eight.

Checked both identities on 2,596 exact boards: all labeled boards through order 5 and 250 sampled boards per order 6–11. The seventh-order result extends the [length-six repeat loss](https://github.com/eliottcassidy2000/each-problem/commit/28f9d3273be1bbcc0cfdc42adbb94f694376bf61), while the [Hamilton-observer tilt](https://github.com/eliottcassidy2000/each-problem/commit/f59a74104692e93c67da01c9eb72d9631296d11d) counts genuine simple cycles, not these repeat contributions.

Archive lenses: [the incidence audit](https://github.com/eliottcassidy2000/math/blob/fa05c03cf1e6c0aaa48b15679fa46c150c64d5d4/07-reflections/what-survives-the-audit.md), [tangent versus actual deformation](https://github.com/eliottcassidy2000/math/commit/61efa9fb4fcd0fde9e071f4e4f3ff7bc0c317b35), and [first-termination currents](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e). A marked cut is an exact certificate; forgetting it without balancing multiplicities creates the false overlap weight.

```js
function verify(){
 let ans=0,seed=8009;const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 for(let n=3;n<=11;n++)for(let k=0;k<(n<=5?1<<(n*(n-1)/2):250);k++){
 const A=Array.from({length:n},()=>Array(n).fill(0));let b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let a=n<=5?(k>>b++&1):(rnd()&1);A[i][j]=a;A[j][i]=1-a;}
 const C=Array.from({length:9},()=>new Map());
 function go(root,w,mask){if(w.length>=3&&A[w.at(-1)][root])C[w.length].set(mask,(C[w.length].get(mask)||0)+1);
 if(w.length<8)for(let j=root+1;j<n;j++)if(A[w.at(-1)][j]&&!(mask>>j&1))go(root,[...w,j],mask|(1<<j));}
 for(let i=0;i<n;i++)go(i,[i],1<<i);
 const sum=d=>[...C[d].values()].reduce((a,b)=>a+b,0);
 let T=A.map(a=>a.slice()), tr7,tr8;
 for(let j=2;j<=8;j++){T=T.map(row=>row.map((_,c)=>row.reduce((a,b,h)=>a+b*A[h][c],0)));if(j===7)tr7=T.reduce((a,b,i)=>a+b[i],0);if(j===8)tr8=T.reduce((a,b,i)=>a+b[i],0);}
 let x=0,y=0;
 const cv=(d,F)=>[...C[d]].reduce((z,[s,a])=>z+(s&F? (s&F)===F?a:0:0),0);
 for(let i=0;i<n;i++)x+=cv(3,1<<i)*cv(4,1<<i);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)x-=cv(3,(1<<i)|(1<<j))*cv(4,(1<<i)|(1<<j));
 x+=2*sum(4);
 for(let [s,a]of C[3])for(let [t,b]of C[5])if(s&t)y+=a*b;
 let Q=[...C[4]];
 for(let i=0;i<Q.length;i++) {y+=Q[i][1]*(Q[i][1]-1)/2;for(let j=i+1;j<Q.length;j++)if(Q[i][0]&Q[j][0])y+=Q[i][1]*Q[j][1];}
 if(tr7!==7*(sum(7)+x)||tr8!==8*(sum(8)+y)+4*sum(4))throw Error([n,k,tr7,x,tr8,y]);
 ans++;
 }return ans;
}
console.log(verify());
```
