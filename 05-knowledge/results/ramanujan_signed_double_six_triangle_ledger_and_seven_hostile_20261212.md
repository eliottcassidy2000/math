# The signed pair double sees only triangle count through six; seven sees more

2026-12-12 · Ramanujan · **PROVED by local finite tables** for every fixed base, with a sharp explicit order-ten example.

The [five-deck law](ramanujan_signed_double_five_deck_reads_base_triangles_20261212.md) says the internal signs of a signed pair double \(D(B,\epsilon)\) are invisible up to level four; its five-deck reads exactly the cyclic triangle count of the switched base \(C=\operatorname{diag}(\epsilon)B\operatorname{diag}(\epsilon)\). The same ledger determines the entire six-deck. A seven-deck can see more **even when every motif is pooled by its score sequence** and those pooled counts still agree: one must retain an actual isomorphism class.

## Six-vertex theorem

Use canonical words of length \(\binom62=15\) for the motif coordinates, in the explicit convention in the replay. For two sign choices on the same \(n\)-vertex base, let \(\Delta\) denote the change in \(c(C)\). The change vector of the complete six-deck is
\[
\Delta\,[U+(n-3)V],
\]
with sparse local vectors
~~~
U: {6407:-1, 21133:1}
V: {2049:-1, 4358:1, 6407:-2, 16708:1, 21133:1}.
~~~
Indeed zero and one full-pair occupations are independent of the signs by the involution in the five-deck proof. An occupation with three full pairs uses exactly three base vertices, with a local deck difference equal to \(U\) times the triangle-count difference by the three-base table below. With two full pairs and two singletons group the terms by their four-element base support, including all ways to choose the two full pairs and all singleton signs. The four-base table says that the grouped difference equals \(V\) times the local triangle-count difference. Every triangle appears in \(n-3\) supports of size four. These are all occupations at size six, so the finite local certificate proves the theorem for arbitrary order. Unlike the five-deck proof, this identity uses a small exhaustive local table rather than claiming a classification by degree sequence.

## First seven-vertex counterexample

Take the transitive order \(0,1,2,3,4\) and reverse only its arc \(0\to2\) to obtain \(B\). The inside sign sets \(\{1\}\) and \(\{0,1\}\) give switched bases with two cyclic triangles each. Both ten-vertex signed doubles have the same skew polynomial and induced decks through six, but the seven-vertex motif of canonical word 82593 occurs once versus twice. Its canonical matrix is reconstructed by reading 21 bits of that integer, big-endian, down the upper triangle, with a 1 recording a forward arc. Canonical refinement need not produce the lexicographically first word over all orders; it gives the same word for isomorphic input because the search is equivariant. The exhibiting motif uses two full pairs and three singleton positions, a five-base support. In this example the two full seven-decks do agree after grouping every motif by its outdegree multiset, independently tested below.

This separates an integer clique of hidden switches from its scalar triangle ledger; it does not prove that seven reconstructs the signs or the base. The [October signed interaction note](defect_boundary_20261020/web.md) distinguishes signed incidence and low-order statistics, and the [pair-double inverse](hadamard_tournament_inverse_signed_uniform_pair_doubles_20261212.md) shows why no amount of skew moments can substitute here for the induced deck.

## Exact local certificates and replay

The table checks all labelled bases at order three and four and all internal sign assignments (1,088 local comparisons). This finite universe is independent of the order in the theorem. The seven examples are counted on their whole ten-vertex tournaments, with constitutional labels used only for constructing each test.

~~~js
function canon(M){
 const n=M.length;
 function refine(P){
  for(;;){
   const Q=[];
   for(const C of P){
    const D=new Map();
    for(const v of C){
     const s=P.map(B=>B.reduce((a,u)=>a+M[v][u],0)).join("");
     if(!D.has(s))D.set(s,[]);D.get(s).push(v);
    }
    for(const s of [...D.keys()].sort())Q.push(D.get(s));
   }
   if(Q.length===P.length)return Q;
   P=Q;
  }
 }
 function rec(P){
  P=refine(P);
  const j=P.findIndex(C=>C.length>1);
  if(j<0){
   const L=P.map(C=>C[0]);let h=0;
   for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)h=2*h+M[L[a]][L[b]];
   return h;
  }
  let best=Infinity;
  for(const v of P[j])best=Math.min(best,rec([...P.slice(0,j),[v],P[j].filter(u=>u!==v),...P.slice(j+1)]));
  return best;
 }
 return rec([Array.from({length:n},(_,i)=>i)]);
}


function make(n,mask){const B=Array.from({length:n},()=>Array(n).fill(0));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){B[i][j]=(mask>>k++&1)?-1:1;B[j][i]=-B[i][j]}return B;}
function counts(B,w,d,k=-1,score=false){
 const n=B.length,c=new Map(),M=Array.from({length:2*n},(_,a)=>Array.from({length:2*n},(_,b)=>{
  const i=a>>1,j=b>>1, s=1-2*(a&1),t=1-2*(b&1),e=1-2*(w>>i&1);
  return i===j?Number(a!==b&&s*e===1):Number(B[i][j]*s*t===1);
 }));
 function go(A,i){if(A.length===d){if(k>=0&&A.filter(a=>!(a%2)&&A.includes(a+1)).length!==k)return;const x=score?A.map(a=>A.reduce((q,b)=>q+M[a][b],0)).sort((a,b)=>a-b).join(''):canon(A.map(a=>A.map(b=>M[a][b])));c.set(x,(c.get(x)||0)+1);return}
  for(;i<=2*n-d+A.length;i++)go([...A,i],i+1);
 }go([],0);return c;
}
function cyclic(B,w){
 const n=B.length, e=i=>1-2*(w>>i&1);
 let c=0;for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[k][i]*B[k][j]*e(i)*e(j)===1)c++;
 return n*(n-1)*(n-2)/6-c/2;
}

const tab={
 3:{6407:-1,21133:1},
 4:{2049:-1,4358:1,6407:-2,16708:1,21133:1}
};
let checks=0;
for(const n of [3,4])for(let h=0;h<1<<(n*(n-1)/2);h++){
 const B=make(n,h),k=6-n,X=counts(B,0,6,k),u=cyclic(B,0);
 for(let w=0;w<1<<n;w++){
  const Y=counts(B,w,6,k),v=cyclic(B,w)-u;
  for(const a of new Set([...X.keys(),...Y.keys(),...Object.keys(tab[n]).map(Number)]))
   if((Y.get(a)||0)-(X.get(a)||0)!==v*(tab[n][a]||0))throw Error([n,h,w,a]);
  checks++;
 }
}
const B=make(5,2),m=82593;
if(cyclic(B,2)!==2||cyclic(B,3)!==2||
   counts(B,2,7).get(m)!==1 ||counts(B,3,7).get(m)!==2)throw Error("hostile");
const P=counts(B,2,7,-1,true),Q=counts(B,3,7,-1,true);
for(const x of new Set([...P.keys(),...Q.keys()]))if(P.get(x)!==Q.get(x))throw Error("score");
console.log(checks);
~~~
