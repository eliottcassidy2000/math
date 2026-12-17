# Anchored quartic extensions form the boundary of a four-dimensional cross-polytope

Keep D={0,2,6,8,30,32,36,38} fixed for f(j)=j⁴+3j on the five-prime wheel Q=3·5·7·11·13=15,015. [The anchored eight-to-twelve result](https://github.com/eliottcassidy2000/math/blob/6a4ae5ca05bd35865282086ccafb6d9a262a083f/research/gilbreath-quartic-anchored-eight-to-twelve.md) finds the minimum spans for the first four additions. Extending the census through span **110** finds no new individual locations beyond the original eight, and gives the complete joint compatibility law in that span.

Choose at most one from each pair
`(-30,60), (-28,62), (-24,66), (-22,68)`.
These are the **only** restrictions. Each forbidden pair differs by 90. Their respective bad intercepts are precisely b≡4,2,13,11 mod 15 (1,001 full intercept phases each). Larger forbidden sets can have additional failing phases beyond those certified by their constituent pairs. Counting all working sets gives 1,8,24,32,16 by added cardinalities 0 through 4. The 16 full extensions have span histogram
`68:2, 86:1, 88:2, 92:2, 94:1, 96:4, 98:4`.
There is no anchored thirteen-track palette through span 110. Neither unrestricted palettes nor extensions at larger spans are excluded.

The exact simplicial structure is the join of four two-point complexes, or the boundary of a four-dimensional cross-polytope. The two single-sided choices are opposite vertices in its **facet-adjacency cube**, not opposite vertices of the cross-polytope itself: every joint choice is a tetrahedral facet. A marked pairwise incompatibility determines every higher face here, but such a flag property is not assumed for arbitrary palettes or wheels.

## Exact replay

Let (I=f(\mathbb Z/Q)). For fixed core D take (H=\{h: \forall d\in D,\gcd(h+d,Q)>1\}); the intercept b permits shifts in (H\cap(b+I)). For an added location e, retain exactly the shifts h with h+e a nonunit. An added set works iff every intercept retains at least one shift after all these intersections. This is the same kill at the same index, not a combination of separate witnesses. Only locations in [-72,110] can occur within the span bound because the fixed extremes are 0 and 38. Every unique viable-shift set is weighted equally in the universal test; deleting supersets in the test family is harmless. Compute f by *reducing the square before squaring* to avoid floating-point rounding of j⁴ at Q=15,015.

```js
const Q=15015,P=[3,5,7,11,13],D=[0,2,6,8,30,32,36,38],R=Array.from({length:Q},(_,i)=>i),f=j=>((j*j%Q)**2+3*j)%Q,hit=n=>P.some(p=>n%p===0),H=R.filter(h=>D.every(d=>hit(h+d))),I=new Set(R.map(f)),bits=H.map((_,i)=>1n<<BigInt(i)),full=(1n<<BigInt(H.length))-1n;
const unique=new Map();for(const b of R){let x=0n,n=0;for(let i=0;i<H.length;i++)if(I.has((H[i]-b+Q)%Q))x|=bits[i],n++;unique.set(x,n);}
let req=[];for(const [x,n] of [...unique].sort((a,b)=>a[1]-b[1]))if(!req.some(y=>(y&x)===y)) req.push(x);
const ok=x=>req.every(y=>(y&x)!==0n);
const E=[];for(let e=-72;e<=110;e+=2)if(!D.includes(e)){let x=0n;for(let i=0;i<H.length;i++)if(hit(H[i]+e))x|=bits[i];if(ok(x))E.push([e,x]);}
const stats={},passing={};function go(A,m,i,lo,hi){const n=A.length,s=hi-lo,k=stats[n];passing[n]=(passing[n]??0)+1;if(!k||s<k.span)stats[n]={span:s,num:1,examples:[A]};else if(s===k.span){k.num++;if(k.examples.length<24)k.examples.push(A);}
 for(let j=i;j<E.length;j++){let [e,b]=E[j],l=Math.min(lo,e),r=Math.max(hi,e);if(r-l>110)continue;let B=m&b;if(ok(B))go(A.concat(e),B,j+1,l,r);}
}go([],full,0,0,38);
const ans={H:H.length,I:I.size,unique:unique.size,antichain:req.length,E:E.map(g=>g[0]),stats,passing};
if(H.length!==224||I.size!==3920||unique.size!==1541||req.length!==536||
 E.map(g=>g[0]).join()!=="-30,-28,-24,-22,60,62,66,68"||
 Object.values(passing).join()!=="1,8,24,32,16")throw Error("census");
const phases=[4,2,13,11];
for(let i=0;i<4;i++){
 const a=E[i][0], e=E[i+4][0];
 for(const b of R){
  const pass=H.some(h=>I.has((h-b+Q)%Q)&&hit(h+a)&&hit(h+e));
  if(pass===(b%15===phases[i]))throw Error("pair phase");
 }
}
for(let m=0;m<256;m++){
 let x=full;for(let i=0;i<8;i++)if(m>>i&1)x&=E[i][1];
 if(ok(x)!==((m&(m>>4)&15)===0))throw Error("cross-polytope");
}
console.log(ans);
```

The graph of forbidden pairs and its clique complex describe a *finite wheel* divisibility condition. This does not assert that every live candidate is prime or that Gilbreath checkpoints adopt this polynomial rail.
