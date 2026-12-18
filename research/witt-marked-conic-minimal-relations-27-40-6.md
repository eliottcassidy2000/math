# Minimal relations of the three-mark Witt conic algebra

The [19-generator theorem](https://github.com/eliottcassidy2000/math/blob/0d28f63a6622ebc9249d7dd17e7b622dd3636d78/research/witt-conic-marked-algebra-sharp-nineteen-generators.md) concerns generators of the algebra. The sharp counts for generators of its **defining ideal** over F₅ are **27 of plane weight 2, 40 of plane weight 3, and 6 of plane weight 4**. There are no higher minimal relations. Plane weight counts a line as one and a conic as two; it is not the ordinary degree of a polynomial in presentation variables.

## Why weight four suffices, in every degree

Use the weighted order (1,2) in the tangent and normal linear coordinates at each of the three distinct marked points. Begin with the 15 line variables L, chosen to restrict to the 15 monomials of degree two in two free binary coordinates and three separately tagged linear factors. Use a temporarily redundant family q_a for Q times the tag a, for every vector a in {0,1,2}³. Products carry the sum of their tags. The following three types suffice.

1. **Line switches (weight 2).** Two pairings of the same four binary factors differ by a multiple of Q after lifting. Their common tag a has entries at most 2 if the difference is nonzero: a multiple of Q in plane degree two is a scalar times Q and Q has marked order exactly 2. Thus use the relation L₁L₂−L₃L₄ = c q_a (right side zero when c=0). Factors with identical tags but different free coordinates are kept distinct on the binary side.
2. **Tag transfer (weight 3).** If a_i<2 and a line carries an i-tag, move one such tag to q_a, using the same line with its mark erased in the target. That line is a linear combination in the basis for its reduced tag. Both terms represent exactly the same plane form with exactly the same total marks.
3. **Conic redistribution (weight 4).** Impose q_a q_b=q_c q_d whenever a+b=c+d.

For a homogeneous relation at plane weight m and fixed total tag n, collect terms with the smallest number k of conic variables. Steps 2 and 3 give each such term the same conic factor: push min(n_i,2k) units of mark i onto the k copies, independently in each coordinate, then redistribute each column of the resulting k×3 tag array into full entries 2, at most one entry 1, and zeros in that order. This is accomplished by pair moves that change just the chosen coordinate. The residual line products have tag (n_i−2k)_+.

Divide the image of the relation by Q^k and restrict to Q=0. Terms with more conic variables vanish. Residual line monomials with different untagged binary powers cannot cancel: all contain exactly the same product of named linear factors, which can be canceled in the binary polynomial domain. Residual products with the same binary powers and tags are pairings of the same multiset, hence connected by pair switches. Applying step 1 therefore removes the entire k-layer modulo terms with at least k+1 copies. Iterate up to floor(m/2). This proves all-weight generation of the kernel, not just a rank test through weight four.

Now substitute weight-two line polynomials for the 23 redundant q_a with |a|≤4, as in the generator theorem. These identities eliminate those variables and preserve the weight of every relation. Four q_a remain. This proves that no minimal relations of weight >4 are possible in the 19-variable presentation.

## Minimality and exact replay

Use Q=XZ−Y² and marked points (1:i:i²) for i=0,1,2 over F₅. This models any three distinct rational marks on a split conic: PGL₂ sends an ordered triple to an ordered triple, and the induced plane transformation preserves the weighted filtration. A change preserving the point and its tangent preserves the ideal filtration with transverse linear coordinate of weight two and the other local coordinate of weight one.

For each plane weight, expand each presentation monomial as an actual plane polynomial and retain all three tags in the row key. Compute the kernel and the span of homogeneous multiples of the lower-weight kernels. This latter span is exactly the degree-m part of S₊I. The counts are:

| weight | presentation monomials | image rank | kernel | lower-weight consequences | new |
|---:|---:|---:|---:|---:|---:|
| 2 | 124 | 97 | 27 | 0 | 27 |
| 3 | 740 | 381 | 359 | 319 | 40 |
| 4 | 3550 | 1120 | 2430 | 2424 | 6 |

Independent image-dimension check: in the layer divisible by exactly k copies of Q, a positive residual tag forces the corresponding total mark, whereas a zero residual tag has 2k+1 possible total marks. The sum of layer dimensions over all tags is the coefficient of z^(2m−4k) in (1+2k(1−z))³/(1−z)^5. Summing gives 97, 381, 1120. Dropping tag coordinates would instead compute relations of the unmarked polynomial image and cannot certify these numbers.

This extends the [second Veronese boundary pairing](https://github.com/eliottcassidy2000/math/blob/727b59df05b28782b24deb6dad0c5a47c7a171e8/research/witt-conic-marked-algebra-minimal-nineteen-generators.md): boundary switches alone are insufficient after conic lifts, and the exact extra degrees describe that cost. This is the weight-115 generated conic model, not the full six-coordinate Witt carrier or the absolute-shtuka construction.

```js
const result=(()=>{

const p=5, mod=x=>(x%5+5)%5, inv=[0,1,3,2,4];
const ps=(...L)=>new Map(L.map(([a,b,c,w])=>[a+8*b+64*c,mod(w)]).filter(([k,v])=>v));
const plus=(A,B,v=1)=>{for(const[k,x]of B){let a=mod((A.get(k)||0)+v*x);if(a)A.set(k,a);else A.delete(k)}return A};
const times=(A,B)=>{let z=new Map;for(const[k,v]of A)for(const[j,w]of B)plus(z,[[j+k,v*w]]);return z};
const X=ps([1,0,0,1]),Y=ps([0,1,0,1]),Z=ps([0,0,1,1]),Q=ps([1,0,1,1],[0,2,0,-1]);
const tangent=t=>ps([1,0,0,t*t],[0,1,0,-2*t],[0,0,1,1]), chord=(s,t)=>ps([1,0,0,s*t],[0,1,0,-s-t],[0,0,1,1]), diff=(A,B)=>plus(new Map(A),B,-1);
const G=[];
let marks=(i,j=null)=>{let z=[0,0,0];z[i]++;if(j!==null)z[j]++;return z.join('')};
let push=(n,P,d)=>G.push({n:[...n].map(Number),P,d});
for(const P of [X,Y,Z])push('000',P,1);
for(let i=0;i<3;i++){push(marks(i),diff(Y,ps([1,0,0,i])),1);push(marks(i),tangent(i),1);
push(marks(i,i),tangent(i),1);
for(let j=i+1;j<3;j++)push(marks(i,j),chord(i,j),1);}
for(const mark of ['222','221','212','122'])push(mark,Q,2);
const mons=d=>{const M=[];function walk(a,w,start){if(!w)M.push(a);else for(let i=start;i<G.length;i++)if(G[i].d<=w)walk([...a,i],w-G[i].d,i)}walk([],d,0);return M};
const rank=(V,getRel=false)=>{let basis=new Map,rels=[];for(let j=0;j<V.length;j++){let z=new Map(V[j]),a=new Map([[j,1]]);while(z.size){let k=Math.min(...z.keys()),v=z.get(k),P=basis.get(k);if(!P){basis.set(k,[plus(new Map,z,inv[v]),plus(new Map,a,inv[v])]);break;}plus(z,P[0],-v);if(getRel)plus(a,P[1],-v);}if(!z.size&&getRel)rels.push(a)}return [basis.size,rels]};
const image=M=>{let n=[0,0,0],A=new Map([[0,1]]);for(let i of M){A=times(A,G[i].P);n=n.map((v,j)=>v+G[i].n[j]);}return new Map([...A].map(([k,v])=>[k+512*(n[0]+16*n[1]+256*n[2]),v]))};
const kernel=d=>rank(mons(d).map(image),true);
const consequence=(M,ms,rels)=>{const index=new Map(M.map((m,i)=>[m.join(),i]));return ms.flatMap(([L,R])=>L.flatMap(l=>R.map(v=>new Map([...v].map(([j,w])=>[index.get([...l,...rels[j]].sort((a,b)=>a-b).join()),w])))));};
const out=[]; const Ks=new Map;
for(let d=2;d<=4;d++){const M=mons(d),[r,R]=kernel(d);let Z=[];for(let i=2;i<d;i++){const [N,L]=Ks.get(i);Z.push(...consequence(M,[[mons(d-i),L]],N))}let b=rank(Z)[0];out.push([d,M.length,r,R.length,b,R.length-b]);Ks.set(d,[M,R]);}
return out;
})();
if(JSON.stringify(result)!=="[[2,124,97,27,0,27],[3,740,381,359,319,40],[4,3550,1120,2430,2424,6]]") throw Error(JSON.stringify(result));
console.log(result);
```
