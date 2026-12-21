# Disjoint-clique proof of the 30 absolute startup guards

[Cauchy's 30-composite bank](https://github.com/eliottcassidy2000/math/blob/f8190270b757181a8fa5a8a5eb8622f37e0286eb/research/cauchy-gilbreath-eight-span-thirty-absolute-composite-guards.md) supplies the upper bound. Here is a lower bound without solving the 224-edge hitting-set problem. For each composite set described here, the replay finds an eight-gap startup tape containing exactly those composites, ending at the actual eighth prime, and failing at one of its eight bottoms.

The following groups of constraints use disjoint composite labels.
- Eleven singleton sets force 11 guards.
- All pairs on seven labels force 6; all pairs on a separate three labels force 2.
- The two single edges {95,105} and {91,93,99} force 1 each.
- All four-subsets of six labels force 3 on a separate group.
- Take another six labels D={133,135,141,143,145,147}. Their four-subsets force three. If only three of D are guarded, two unguarded labels remain in D−{133}; together with 111 they form an additional bad edge. Hence this group needs four.
- Two disjoint final edges force one guard apiece.

Summing gives 11+6+2+1+1+3+4+1+1=30. The elementary lower bound uses 79 pinned witnesses rather than a search over hitting sets. The eight-gap startup is finite; no claim about infinite prime renewal is made.

```js
function witness(C){
 const p=[],isP=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;};
 for(let i=3;i<300;i+=2)if(isP(i))p.push(i);
 const R=(E,x)=>{const z=[x];for(const y of E)z.push(x=Math.abs(x-y));return z;};
 let edge=[];
 for(let i=0;i<45;i++){
  const a=p[i],b=p[i+8];if(i)edge=R(edge,(a-p[i-1])/2);
  if(C.some(n=>n<=a||n>=b||isP(n)))continue;
  for(let s=128;s<256;s++){
   const T=p.slice(i+1,i+9).filter((_,j)=>(s>>j)&1).concat(C).sort((a,b)=>a-b);
   if(T.length!==8)continue;
   let old=a,E=edge;
   for(let j=0;j<8;j++){E=R(E,(T[j]-old)/2);old=T[j];if(E.at(-1)>1)return {a,T,j:j+1};}
  }
 }
 return null;
}
function choose(V,k){
 if(!k)return [[]];if(V.length<k)return [];
 return choose(V.slice(1),k-1).map(e=>[V[0],...e]).concat(choose(V.slice(1),k));
}
const force=[9,15,21,25,27,33,35,39,45,49,51],A=[55,57,63,65,69,75,77],B=[81,85,87],C=[115,117,119,121,123,125],D=[133,135,141,143,145,147];
const groups=[
 [force.map(n=>[n]),11],
 [choose(A,2),6],
 [choose(B,2),2],
 [[[95,105]],1],
 [[[91,93,99]],1],
 [choose(C,4),3],
 [choose(D,4).concat(choose(D.slice(1),2).map(e=>[111,...e])),4],
 [[[183,185,189,195]],1],
 [[[201,203,205,207,245,247,249]],1]
];
const used=new Set();
for(const [G] of groups){
 const V=new Set(G.flat());
 for(const v of V){if(used.has(v))throw Error("groups overlap");used.add(v);}
 for(const c of G)if(!witness(c))throw Error("missing pinned witness "+c);
}
console.log({constraints:groups.reduce((s,g)=>s+g[0].length,0),lower:groups.reduce((s,g)=>s+g[1],0)});

```
