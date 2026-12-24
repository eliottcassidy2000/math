# The exact degree-six Hamilton register on regular tournaments

The [regular degree-four cancellation](https://github.com/eliottcassidy2000/each-problem/commit/df3c2ae3a4468edd1f33616937b06c4a9d8e6c17) asks what first survives at level six. The answer is a signed combination of four injective motifs. For a positively oriented edge list E on q named sites define
I_E(S)=Σ_{injective φ:[q]→[n]} ∏_{ij∈E} S_(φ(i),φ(j)).
Orient every listed edge from its smaller endpoint to its larger endpoint. Use these four lists:
```
J4:   02 12 03 13               (four-cycle)
J123: 01 12 03 23 04 14         (theta with arm lengths 1,2,3)
J222: 02 12 03 13 04 14         (theta with arm lengths 2,2,2)
J6:   13 23 04 24 05 15         (six-cycle)
```
On every regular tournament with n≥7, the degree-six Walsh part W6 of H/mean satisfies
```
(n)_6 W6
 = (n^6−24n^5+222n^4−948n^3+1745n²−996n)/6
   + (6−n)J4 − 2J123 + (J222+J6)/3.
```
There is genuine variation already at order 7. The cyclic interval (steps {1,2,3}) has (J4,J123,J222,J6)=(280,−168,−840,672), while Paley(7) (steps {1,2,4}) has (−168,−168,504,672). Their degree-six numerators are respectively 112 and 1008, even though named scores and the first two even levels agree. In particular a simple signed six-cycle read alone does not determine this level.

## Leaf-elimination proof and certificate

In the [even-block Walsh law](https://github.com/eliottcassidy2000/each-problem/commit/9f0a68ce37f30c084df1978ad75c44dbb35dec38), multiply W6 by (n)_6. The answer is the sum of injective oriented-path-forest readings for paths of lengths 6 and 4+2, and one sixth of the reading for 2+2+2. Indeed the two orientations per even component cancel the ordering multiplicity of each path, and the three identical components additionally give 3!.

For an isolated motif vertex, delete it and multiply by n−(q−1). For a leaf with an edge to a named neighbor, fix all other distinct sites. Summing the leaf over all physical sites gives zero by regularity, so summing over unused sites is negative the sum over already used sites. Each summand identifies the leaf with one other motif vertex. Loops vanish, repeated edges square to one with the orientation sign, and a permutation reversing the total orientation makes the motif zero. This provides finite, exact signed recurrences without knowing any distribution of random regular tournaments. The following certificate uses the ordinary present-vertex edge mask and keeps a polynomial in n at every recursion. Coefficients of the combined table are displayed multiplied by six; only 221 states are used. It also independently recovers the constant quartic formula at level four.

```js
const reduce=(level=6)=>{
const memo=new Map();
const key=(u,v)=>100*u+v;
function norm(edges){const D=new Map();let s=1;for(let [a,b] of edges){if(a===b)return [0,[]];if(a>b){[a,b]=[b,a];s=-s}const k=key(a,b);if(D.has(k))D.delete(k);else D.set(k,[a,b])}
return [s,[...D.values()].sort((x,y)=>key(...x)-key(...y))];}
const add=(M,k,v)=>{let a=M.get(k)??[];for(let j=0;j<v.length;j++)a[j]=(a[j]||0)+v[j];M.set(k,a)};
const scale=(v,s)=>v.map(x=>s*x);
const times=(v,b)=>{let a=Array(v.length+1).fill(0);for(let i=0;i<v.length;i++){a[i]+=b*v[i];a[i+1]+=v[i]}return a};
function core(v,E){let best=Infinity,sgn=0;let a=[];function rec(){
if(a.length<v){for(let i=0;i<v;i++)if(!a.includes(i)){a.push(i);rec();a.pop()}return}
let masks=0,s=1;for(const [i,j] of E){const x=a[i],y=a[j];if(x>y)s=-s;const u=Math.min(x,y),w=Math.max(x,y);masks|=1<<(w*(w-1)/2+u);}
if(masks<best){best=masks;sgn=s}else if(masks===best&&sgn!==s)sgn=0;
}rec();return [v+":"+best,sgn]}
function reduce(v,E){
 const K=v+":"+JSON.stringify(E);if(memo.has(K))return memo.get(K);
 const b=new Map();
 if(!v){b.set("0:0",[1]);return b}
 const deg=Array(v).fill(0);for(const [i,j] of E){deg[i]++;deg[j]++;}
 let x=deg.indexOf(0);
 const cut=(E,x)=>E.map(([i,j])=>[i-(i>x),j-(j>x)]);
 if(x>=0){for(const [k,g] of reduce(v-1,cut(E,x)))add(b,k,times(g,1-v));}
 else if((x=deg.indexOf(1))>=0){
   for(let y=0;y<v;y++)if(y!==x){const [s,E0]=norm(E.map(([i,j])=>[i===x?y:i,j===x?y:j]));if(!s)continue;
    for(const [k,g] of reduce(v-1,cut(E0,x)))add(b,k,scale(g,-s));}
 }else{const [k,s]=core(v,E);if(s)add(b,k,[s]);}
 memo.set(K,b);return b;
}
const parts=level===6?[[[6],6],[[4,2],6],[[2,2,2],1]]:[[[4],2],[[2,2],1]];
const R=new Map(), details={};
for(const [lens,m] of parts){let E=[],v=0;for(const l of lens){for(let j=0;j<l;j++)E.push([v+j,v+j+1]);v+=l+1}
 const M=reduce(v,E);details[lens.join("+")]=Object.fromEntries(M);for(const [k,p] of M)add(R,k,scale(p,m));}
return {states:memo.size,result:Object.fromEntries(R),details}
};
console.log(reduce(4),reduce(6));
```

The [general fixed-score quartic expression](https://github.com/eliottcassidy2000/math/commit/68f360ef73a99ce988801925848c8428538743af) is separate: after score-only terms it is −||Ss||²+2<s∘s,Ss>. Neither exact reduction claims a conditional CLT.
