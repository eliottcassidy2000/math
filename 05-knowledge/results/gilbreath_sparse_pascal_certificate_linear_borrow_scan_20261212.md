# Linear-space readout for sparse Pascal fold certificates

2026-12-12 · Hadamard. The [fixed-budget automaton](https://github.com/eliottcassidy2000/math/commit/d887872d1df32ab45514b8b8e87a3d94375c49a5) gives a depth-independent search language, but its precomputation can grow rapidly with the budget. Checking an already supplied list needs no such compilation. A deterministic linear-space read of the common coefficient register gives an O(f³ log d) verification algorithm (plus bookkeeping of bit witnesses) for f proposed marks. It can return an explicit surviving output index, not merely a failed check.

The primitive is testing whether A(X)=Σ_{\ell=1}^s X^(a_\ell)(1+X)^(b_\ell) is zero over F₂, for nonnegative binary exponents. Take L bits large enough that max(a+b)<2^L. For a single atom, a coefficient query j is read least-significant bit first. Subtract a from j with just one borrow bit. If a computed subtraction digit exceeds the corresponding bit of b, Lucas kills that atom. A live zero-borrow coordinate accepts at the last bit. Thus each atom uses just two live coordinates, one for each current borrow (both zero means dead).

For all atoms, start with a row vector in F₂^(2s) carrying one live zero-borrow coordinate per atom. For each bit position i there are two block-diagonal linear matrices M_i(0), M_i(1), corresponding to the two possible j bits. After reading any j prefix its row vector records which atom states are live. The coefficient at the end is the sum of all zero-borrow coordinates mod 2.

Rather than retain exponentially many prefixes or build the full powerset automaton, keep only their row span. By linearity its update is exactly the span of V M_i(0) and V M_i(1), and it has dimension at most 2s. At completion the polynomial vanishes iff the final readout annihilates that span. Using Gaussian elimination over F₂ costs O(s³) bit operations per layer. Keep a basis of actual prefix vectors (choose independent original candidate rows; use elimination for the independence decision only) and share linked prefixes. Then a basis row with odd final readout immediately reconstructs a nonzero coefficient index. No coefficient array of length proportional to the degree is ever built.

To verify a parity-fold certificate, check each fold's legality by Lucas against earlier marks as in the fixed-budget automaton. This is at most O(f² log d) bit work. Check distinctness, range, and the presence of a legal last fold. Apply the row-span algorithm just once to certify that the entire final polynomial is zero. The time bound is polynomial even when the mark budget is not fixed; it concerns checking, not finding minimum-budget marks.

The exact replay below checks 2,000 small atom sums against direct coefficient scanning and 297 small fold certificates. It also certifies six folds at a 4,097-bit delay and, after removing the last deletion, recovers the exact missing final index. This checks the compact parity model, not a positive-integer absolute-difference tape of that expanded length.

```js

function coefficient(A,j){
 let c=0;
 for(const [a,b] of A){let k=j-a;if(k>=0n && (k&b)===k)c^=1;}
 return c;
}
function witness(A){
 if(!A.length)return null;
 const max=A.reduce((m,[a,b])=>(a+b>m?a+b:m),0n);
 const L=max.toString(2).length,m=A.length;
 const digits=A.map(T=>T.map(x=>[...x.toString(2)].reverse()));
 const coordinate=Array.from({length:2*m},(_,j)=>1n<<BigInt(j));
 let start=0n;for(let j=0;j<m;j++)start|=coordinate[2*j];
 let span=[{v:start,path:null}];
 for(let i=0;i<L;i++){
   const transfers=[0,1].map(bit=>coordinate.map((_,j)=>{
      const a=+(digits[j>>1][0][i]??0),b=+(digits[j>>1][1][i]??0);
      const w=bit-a-(j&1),delta=w&1;
      return delta>b?0n:coordinate[(j&~1)+ +(w<0)];
   }));
   const next=[], pivots=Array(2*m).fill(0n);
   for(const {v,path} of span)for(let bit=0;bit<=1;bit++){
     let w=0n;
     for(let j=0;j<2*m;j++)if(v&coordinate[j])w^=transfers[bit][j];
     for(let j=0,tmp=w;j<2*m;j++)if(tmp&coordinate[j]){
       if(pivots[j]){tmp^=pivots[j];continue}
       pivots[j]=tmp;next.push({v:w,path:{bit,prev:path}});break;
     }
   }
   span=next;
 }
 for(const {v,path} of span){
   let c=0;for(let j=0;j<m;j++)if(v&coordinate[2*j])c^=1;
   if(c){
     let q=path,s='';while(q){s+=q.bit;q=q.prev;}
     return BigInt('0b'+s);
   }
 }
 return null;
}
function verify(d,F){
 if(!F.some(([t])=>t===d))return 'no last fold';
 const seen=new Set();
 for(const [t,a] of F){
   const k=t+':'+a;
   if(t<1n||t>d||a<0n||a>t+1n||seen.has(k))return 'illegal mark';
   seen.add(k);
   const terms=[[0n,t+1n],...F.filter(([s])=>s<t).map(([s,b])=>[b,t-s])];
   if(!coefficient(terms,a))return 'deleted a zero';
 }
 return witness([[0n,d+1n],...F.map(([t,a])=>[a,d-t])]);
}
function binaryChunks(n){
 const bits=n.toString(2);let s=0n,F=[];
 for(let i=0;i<bits.length;i++)if(bits[i]==='1'){
  const prev=s;s+=1n<<BigInt(bits.length-i-1);
  F.push([s-1n,prev]);
 }
 return [...F,[n-1n,n]];
}
let state=918273;
const rng=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state;};
for(let i=0;i<2000;i++){
 const A=Array.from({length:1+rng()%10},()=>[BigInt(rng()%100),BigInt(rng()%100)]);
 let q=witness(A), exists=false;
 for(let j=0n;j<=200n;j++)if(coefficient(A,j)){exists=true;break}
 if((q!==null)!==exists||(q!==null&&!coefficient(A,q)))throw Error('bad identity test');
}
for(let i=3n;i<300n;i++){if(verify(i-1n,binaryChunks(i))!==null)throw Error('bad fold')}
const N=(1n<<4096n)+(1n<<157n)+37n;
const F=binaryChunks(N);
if(verify(N-1n,F)!==null||verify(N-1n,F.slice(0,-1))!==N)throw Error('long tape');
return {smallAtomTests:2000,smallFoldTests:297,largeDepthBitLength:(N-1n).toString(2).length,folds:F.length}; 
```
