# Mixed-depth holonomy determines the marked comparison group

Extend [Shannon's dyadic carry flag](https://github.com/eliottcassidy2000/math/commit/88c14d97c3f1e74d23014e5f3b62d68b2b3caff9) and the [even-modulus odd-cycle atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-even-modulus-odd-cycle-gluing.md). In the ordinary sign chart an odd chord charges one factor of 2. If comparisons carry arbitrary local units, that charge becomes an exact holonomy valuation and can vary by component. The marked quota retains the interacting carries at their actual depths.

## Set-up and theorem

Work over R=Z_p (or perform the same calculations at a fixed precision with compatible integral lifts). Take an oriented version of an undirected graph and assign an edge gain u_e∈R^×. The read on a directed edge a→b is r_b−u_e r_a; in addition read Σ_v w_v r_v for vector weights w_v∈R^q. For a fixed rooted spanning forest let h_v be the unit transport of the root to v, taking inverse gains on backward steps. Let η_e=u_e h_a/h_b be the normalized holonomy of a chord. In each component set t_j=min v_p(1−η_e), with t_j=∞ if every chord closes (including trees). The finite t_j are the valuations of the component's intrinsic holonomy ideal: the fundamental cycles generate all holonomies, and 1−xy=(1−x)+x(1−y) for units.

Let o count components with finite t_j and β be the cycle rank. Put A_j=Σ h_v w_v for each finite-depth component and form B from the same weighted transports in the flat components. Write H=R^q/im B and a_j=[A_j] in H. The cokernel is
```
R^(β−o) ⊕ E,
E = (R^o ⊕ H)/<(p^t_j e_j,a_j): j=1,…,o>.
```
In particular H injects into E; E/H is ⊕_j R/(p^t_j), where t_j=0 gives the trivial factor. For every precision e≥1 one has
```
H ∩ p^e E = p^e H + Σ_j R p^max(e−t_j,0) a_j,
|E/p^eE| = p^Σ_j min(e,t_j) · |H/(p^eH+Σ_j R p^max(e−t_j,0) a_j)|.
```
Multiply by p^(e(β−o)) for all the chord-check states. This gives exact finite comparison sizes, determines the p-primary invariant factors through successive differences, and retains joint quota dependencies. The case u_e=−1 reduces to Shannon's flag for p=2 and the prime-to-two collapse at odd p.

## Proof

Use the tree-edge readings and the one root coordinate per component as coordinates for the source; invertible tree gains make the transformation unimodular over R. Clear those edge rows and columns. Each remaining chord in its component has root coefficient h_b−u_e h_a=h_b(1−η_e), and the quota has root coefficient A_j or the corresponding B column. In a component with finite t_j select a least-valuation chord, normalize its unit coefficient and subtract multiples of it from other chord rows. All those other rows vanish on the roots. Quotienting by the flat-root columns gives exactly the stated presentation. Since the p^t_j are nonzero in R, the relation submodule cannot meet H alone. For an element of H to lie in p^eE the j-th root coordinate of its representative must be canceled with a relation multiplier λ_j for which p^t_j λ_j is divisible by p^e. This is equivalent to λ_j∈p^max(e−t_j,0)R. The exact sequence of quotient groups then yields the displayed cardinality.

## Identical mod-2 marks can miss a whole deeper lift

Take two gain triangles with holonomy 5 over Z_2 (two tree gains 1 and chord gain 5), so t_1=t_2=2. Two isolated quota controls give H=C4⊕C4. Choose the weighted root marks a_1=(1,0), a_2=(1,2) in chart I; use a_1=a_2=(1,0) in chart II. These have the same mod-2 marks term by term and the same holonomy depths. In both cases eliminate the first H generator using the first root relation; it gives C16. In chart I the remaining two generators have relations 4u+2v=0 and 4v=0, yielding C8⊕C2. In chart II they instead have the independent relations 4u=4v=0, yielding C4⊕C4. The groups therefore have 8 states each modulo 2, but 32 versus 64 modulo 4. This illustrates why a first-level binary rank does not extend to thicker holonomy; one needs the actual marked columns and their precision-dependent multiples.

At a fixed modulus p^e an equivalent direct decoder first solves each normalized root equation p^t_j x_j=b_j, which tests the required divisibility and leaves a choice subgroup at level p^(e−min(e,t_j)). The shifts of the weighted quotas are then exactly the span of the scaled columns in the formula. Thus this is an explicit same-frame gluing test, not a proof of unrestricted #600 or a construction of a global absolute shtuka. An arbitrary physical cost can still be priced by the finite comparison group once its allowed local moves are specified.

Archive draws: [Busch/Neményi inverse fibers](https://github.com/eliottcassidy2000/math/commit/f941088d7f9c9e076c63cf35450c69227dbdb92c) suggest separating free chart directions from charged seams; the [six-vertex flip-rank census](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0) illustrates why a stable binary summary can fail on a larger chart; the [Morley reflection and 2-isogeny proof](https://github.com/eliottcassidy2000/math/commit/5e15cb277731c4ec468e8e5a9d4e483ccf0920dc) suggests keeping the precision where the carried term first appears. Only the local module calculation proves the present formula.

## Exact finite replay

Compare direct image enumeration with the quotient formula in 800 tests at both 2 and 3. In the code the precision-clipped t=e includes flat components; their quota contributions have coefficient one and their uncanceled roots are accounted for by p^t.

```js
const im=(cols,m,n)=>{if(!n)return 1;let T=new Map([['0,'.repeat(n),new Array(n).fill(0)]]);for(let i=0;i<cols.length;i++){const S=new Map();for(const x of T.values())for(let j=0;j<m;j++){const y=x.map((v,k)=>((v+j*cols[i][k])%m+m)%m);S.set(y.join(','),y);}T=S;}return T.size;};
let seed=20261214;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
let checks=0;
for(const p of [2,3]) for(let run=0;run<160;run++){
 const n=1+rand(5), q=1+rand(3), W=Array.from({length:n},()=>Array.from({length:q},()=>rand(7)-3));
 const E=[], components=[];
 const unit=()=>1+p*rand(p*p+1);
 let i=0;while(i<n){const end=Math.min(n,i+1+rand(3)),R=[1],C=[];for(let v=i+1;v<end;v++){const g=unit();E.push([v-1,v,g]);R.push(g*R.at(-1));}
 for(let a=i;a<end;a++)for(let b=a+1;b<end;b++)if(rand(2)){const g=unit();E.push([a,b,g]);C.push(R[b-i]-g*R[a-i]);}
 const A=W[0].map((_,j)=>R.reduce((s,x,k)=>s+x*W[i+k][j],0));components.push([A,C]);i=end;}
 const cols=W.map((w,v)=>E.map(([a,b,g])=>v===b?1:v===a?-g:0).concat(w));
 for(let e=1;e<=(p===2?3:2);e++){const m=p**e;const t=c=>{if(c===0)return e;let j=0;while(j<e&&c%p===0){j++;c/=p;}return j;};
 let T=0;const H=[];for(const [A,C] of components){const j=Math.min(e,...C.map(t));T+=j;H.push(A.map(x=>x*p**(e-j)));}
 const predicted=BigInt(m)**BigInt(n)/BigInt(p)**BigInt(T)*BigInt(im(H,m,q));if(predicted!==BigInt(im(cols,m,E.length+q)))throw Error('image');checks++;}
}
console.log(checks);
```
