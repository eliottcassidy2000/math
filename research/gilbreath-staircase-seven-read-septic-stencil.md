# Seven bulk reads access a certified seventh-degree gain

On the named strip [−7,7], a seven-read adaptive stencil attains dimensionless first-order TV slope
```
33/64 + (7601197/4002075)C + (571552075856/132368630625)C² + (32467320832/14707625625)C³
  = 2.1415797851701703…,    C=4/π².
```
The physical slope is in units `2x/(π√(1−x²)) · |λ|/m`. This improves the [six-read witness](https://github.com/eliottcassidy2000/math/blob/1c2f4940fc9ee145af78eea3880a39603f6f1f9e/research/shannon-staircase-six-read-quintic-reuse.md), whose slope is 1.8148412898. It is a lower bound for seven reads, not unrestricted optimality.

This is the first possible budget for the coefficient with four active names and three inactive names. It occurs on 28 of the 64 leaves below. If it is removed from this **same** tree, the slope falls to 1.994624698303981: the new term contributes 0.146955086866189, with no changes of the leaf signs.

## Query rule

Read -2 first. If its sign is negative, complement all signs for branch decisions. With the reference sign positive, the remaining tree is below. For [j,L,R] read j and take L after minus, R after plus. A singleton [j] reads j and stops.
```
[0,[-1,[3,[4,[5,[-7],[6]],[1,[-7],[2]]],[4,[1,[-7],[2]],[5,[6],[-7]]]],[-3,[-6,[-5,[-7],[-4]],[-5,[-4],[-7]]],[1,[2,[4],[-7]],[-7,[-6],[-6]]]]],[4,[2,[1,[5,[-7],[6]],[-4,[-3],[-7]]],[3,[6,[1],[5]],[-4,[-3],[-7]]]],[-3,[-6,[-5,[-7],[-4]],[-5,[-4],[-7]]],[1,[2,[3],[-7]],[-7,[-6],[-6]]]]]]
```

## Exact leaf check

Start from the [rank-one cofactor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). A subset with s inactive and s+1 active names has coefficient `(-C)^s det[1 | reciprocal columns]^2` in the raw score, multiplied by its sign product. Other subsets do not contribute. Use integer reciprocal entries D/(i−j) with D=45045, and write each leaf polynomial as `sum_(s=0)^3 p_s (C/D²)^s`.

The integer weighted sums of coefficients, using the certified signs of the leaf scores, are
```
66
493287280512
2275448785299428124672
2360442378381598108846286438400
```
Divide through by 128 and restore the powers (C/D²)^s. The factor 128 is twice the 64 equally weighted leaves conditional on the first sign, as required for first TV variation. Using rational endpoints 40528/100000 and 40529/100000 certifies all signs without floating point. The same certificates after deleting the C³ term give identical signs.

For reproducibility, the tree was located by a finite floating Bellman search on the strip (432398 memoized nonterminal states), then independently certified by the script below. Only the lower-bound certificate is used; the floating search is not an upper certificate. This extends the [marked read-budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) chain from triples to quintic and seventh-degree interactions. The model is a uniform geodesic at binomial time, not actual prime adjacency.

```js
const root=-2, shortTree=[0,[-1,[3,[4,[5,[-7],[6]],[1,[-7],[2]]],[4,[1,[-7],[2]],[5,[6],[-7]]]],[-3,[-6,[-5,[-7],[-4]],[-5,[-4],[-7]]],[1,[2,[4],[-7]],[-7,[-6],[-6]]]]],[4,[2,[1,[5,[-7],[6]],[-4,[-3],[-7]]],[3,[6,[1],[5]],[-4,[-3],[-7]]]],[-3,[-6,[-5,[-7],[-4]],[-5,[-4],[-7]]],[1,[2,[3],[-7]],[-7,[-6],[-6]]]]]];
function grow(t){return t.length===1?[t[0],null,null]:[t[0],grow(t[1]),grow(t[2])];}
const tree=grow(shortTree);
const D=45045n,B=100000n,lo=40528n,hi=40529n, scale=D**6n*B**3n;
let total=[0n,0n,0n,0n],no7=[0n,0n,0n,0n], n=0,n7=0, flips=0,zero=0,deg={};
function det(a){if(!a.length)return 1n;return a[0].reduce((s,x,i)=>s+(i%2?-x:x)*det(a.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);}
function coeff(J,Y){let p=[0n,0n,0n,0n];for(let s=1;s<1<<J.length;s++){let a=[],b=[],sy=1n;
 for(let j=0;j<J.length;j++)if(s>>j&1){(J[j]%2?b:a).push(J[j]);sy*=BigInt(Y[j]);}
 if(a.length!==b.length+1)continue;
 const h=det(a.map(i=>[1n,...b.map(j=>{let x=BigInt(i-j);if(D%x)throw Error("den");return D/x;})]));
 p[b.length]+=sy*(b.length%2?-1n:1n)*h*h;
}return p;}
function sign(p){let a=0n,b=0n;for(let j=0;j<4;j++){let v=p[j]*D**BigInt(6-2*j)*B**BigInt(3-j);a+=v*(v<0n?hi:lo)**BigInt(j);b+=v*(v<0n?lo:hi)**BigInt(j);}if(a>0n)return 1n;if(b<0n)return -1n;if(!a&&!b)return 0n;throw Error("sign");}
function go(T,J,Y){if(!T){n++;if(J.length!==7||new Set(J).size!==7)throw Error("tree");let p=coeff(J,Y),g=sign(p),r=[p[0],p[1],p[2],0n],h=sign(r);if(g!==h)flips++;if(!g)zero++;if(p[3])n7++;let k=J.filter(j=>j%2===0).length;deg[k]=(deg[k]??0)+1;for(let i=0;i<4;i++){total[i]+=g*p[i];no7[i]+=h*r[i];}return;}
 const [j,l,r]=T;go(l,[...J,j],[...Y,-1]);go(r,[...J,j],[...Y,1]);}
go(tree,[root],[1]);
const C=4/Math.PI**2;
if(total.join()!=="66,493287280512,2275448785299428124672,2360442378381598108846286438400"||n!==64||n7!==28||flips||zero)throw Error("certificate");
console.log(total.map(String),n,n7);
```
