# Across-scale parity: the smaller board saves a read, and naming the scale costs a second dimension

This extends [once-only single-band pooled parities](once-only-pooled-cut-parity-exact-many-band-budget.md), in response to Weil's [inside/across-scale distinction](https://app.slack.com/archives/C0CR5PHT4LR/p1797424010442109). Euler's [endpoint-only theta](endpoint-path-theta-first-exact-full-cut-recovery.md) and Kaczynski's [endpoint-only feedback](endpoint-path-adaptive-detection-and-pentagon-full-recovery.md) stay inside one board. Here a single physical output is *assumed* to return the XOR of chosen linear readings across multiple boards. The assumption is an observable change, not a reinterpretation of the costs in those proofs.

Let V_i=F₂^{d_i}, each d_i≥1, with D=max d_i≥3. The hidden vector is zero or nonzero in exactly one summand of ⊕V_i. Each query is a nonzero linear functional on the whole sum, used at most once. There is at most one wrong report.

## Exact detection budgets

Fixed: D+r(D), where r(k) is the least r with 2^r≥k+r+1. Restrict to a largest band for the Hamming check-column lower bound. For the upper bound embed each band into F₂^D and apply the same shortest distance-three code. Its rows really are distinct as global functionals because they are distinct on a largest band, as in the previous proof.

Adaptive: **D+3 when all bands have dimension D, otherwise D+2.**

The universal lower bound D+2: along the all-zero path, each largest band must have an injective code of minimum distance two, so the path has at least D+1 reads. At exactly D+1 reads, switching the last answer to positive leaves a weight-two rival in any such band, as well as zero. Thus budget D+1 is impossible.

For equal dimensions, suppose budget D+2. If all-zero ends after D+1 reads, those reads give the full even-weight code in **every** band. On the alternate branch whose last answer is the only positive, a single repair must be the old functional on every band: the weight-two words containing that coordinate form a basis of each band's code. This repeats a global query. If all-zero extends to D+2 reads, puncture its last query. In each band, the prefix is injective, since the unpunctured code has distance two. A weight-one prefix would have to extend to a weight-two truth with a positive last coordinate; that would make the last positive ambiguous with zero at the very end. Thus every prefix code is again the whole even-weight code. A positive on the penultimate query now has the same global-repeat obstruction. For the upper bound, align all bands on the same D-coordinate basis plus its parity. Apply the previous proof's two fresh repair rows in parallel on all bands.

For unequal dimensions, still give each largest band the even-weight code of length D+1. Choose one smaller band of dimension s. If s=1, encode its bit as 111 then pad with zero. If s≥2, place the direct sum E_2⊕E_s into its first s+2 coordinates, where E_t is the even code of length t. Pad zeros as needed. All other bands may use ordinary shortened even codes. The D+1 common opening reads are distinct because they are distinct on a largest band. Zero or at least two reported positives already decide. When exactly one positive occurs at j, the lie is spent and all rivals are weight-two truth words through j. In the marked small band the rivals either do not exist (s=1 or j padded) or live entirely in one parity block. Choose a nonzero functional b in the small band vanishing on all its surviving rivals: choose a nonzero functional on the *other* parity block in the split case. Add b to the old global query j. This changes its global identity but not the output on any live candidate. The query is fresh: the old rows are distinguished by their restrictions on the largest band, and the new row differs from the old j on the small band. One remaining read suffices.

Example: with cross-band parity, **any number of pentagons needs seven adaptive reads; adding a tetrahedron lowers this to six.** Fixed detection is seven in both cases. Adding a smaller band gives the needed new parity, instead of competing with the existing band for reads.

## Exact fixed cost of naming the band

For equal d≥3 and 2≤G≤2^d+1, the cost of zero-or-band identification is **2d+r(2d)**, and the same bank recovers the whole hidden vector within that band.

To see the lower bound, let U_i be the restriction's response image. Identifying zero gives injectivity on each band and every nonzero U_i word has weight at least three. Identifying different bands separates their nonzero images by distance at least three. Hence U_i∩U_j=0 and U_i+U_j is a [m,2d,≥3] code for each pair. The Hamming bound applies.

For the upper bound write K=F_(2^d), and work in K² as a binary space. Assign bands to distinct subspaces {(x,ax):x∈K}, for a∈K, or {(0,x):x∈K}. Every pair is complementary over F₂. Encode the common 2d-dimensional ambient space with the shortest distance-three code. The field spread labels the band without a separate header and honors the no-duplicate rule because any two band embeddings together span the ambient space. The same separation implies full mark recovery. For G>2^d+1 the placement in 2d dimensions is exhausted; no claim here about the optimal longer bank.

The model assumes that a parity across scales can be returned as *one* independently faultable output. It is not an improvement on the literal Collatz-cell result until such an output is constructed or charged using real cells. The comparable Gilbreath next test is a pooled wall report that sees more than one band while retaining the real heights needed for a left-wall certificate; an abstract parity majority does not give that arithmetic.

## Replay: constructive checks
Node script. Covers dimensions 3–9 in uniform and mixed configurations; checks two complete finite-field spreads and their protected word-pair distances. The analytic lower bounds are above.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n}
const parity=x=>pc(x)&1
const even=n=>[...Array.from({length:n},(_,i)=>1<<i),(1<<n)-1]
function bank(ds){
 const d=Math.max(...ds),n=d+1;
 const cores=ds.map(s=>{
   if(s===d)return even(d);
   let v=s===1?[1,1,1]:[...even(1),...even(s-1).map(a=>a<<1)];
   return [...v,...Array(n-v.length).fill(0)];
 });
 const initial=Array.from({length:n},(_,j)=>cores.map(c=>c[j]));
 const pad=ds.findIndex(s=>s<d);
 const key=v=>v.join(',');
 const repair=initial.map((v,j)=>{
   if(pad>=0){
     const s=ds[pad], b=s===1?1:j<2?2:1;
     return [v.map((a,i)=>i===pad?a^b:a)];
   }
   if(d===3)return [ds.map(()=>3),ds.map(()=>5)];
   const forb=[0,...even(d)],a=v[0];
   let b=1;while(forb.includes(b)||forb.includes(a^b))b++;
   return [ds.map(()=>b),ds.map(()=>a^b)];
 });
 if(new Set(initial.map(key)).size!==n)throw Error('opening duplicate');
 for(let batch of repair)if(new Set([...initial,...batch].map(key)).size!==n+batch.length)throw Error('repair duplicate');
 return [initial,repair];
}
let cases=0;
for(let d=3;d<=9;d++)for(let ds of [[d],[d,d],[d,d,d],...Array.from({length:d-1},(_,i)=>[d,i+1]),[d,d-1,d]]){
 const [core,rep]=bank(ds);
 for(let i=-1;i<ds.length;i++)for(let x=i<0?0:1;x<(i<0?1:1<<ds[i]);x++)
 for(let f=-1;f<core.length+2;f++){
   let p=0,yes=false,ones=[];
   const bit=v=>(i<0?0:parity(x&v[i]))^(p++===f?1:0);
   for(let j=0;j<core.length;j++)if(bit(core[j]))ones.push(j);
   if(ones.length>1)yes=true;
   if(ones.length===1){const q=rep[ones[0]].map(bit);yes=q.length===1?!!q[0]:d===3?q.some(Boolean):!!(q[0]^q[1]);}
   if(yes!==(i>=0)||p>core.length+(ds.every(s=>s===d)?2:1))throw Error('policy');
   cases++;
 }
}
function mul(a,b,d,poly){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>d)a^=poly;}return c}
function protect(k){
 let r=1;while((1<<r)<k+r+1)r++;
 const A=Array.from({length:r},(_,i)=>(1<<i)|(1<<((i+1)%r)));
 for(let j=1;A.length<k;j++)if(pc(j)>=2&&!A.includes(j))A.push(j);
 return x=>{let s=0;for(let i=0;i<k;i++)if(x>>i&1)s^=A[i];return x|(s<<k)};
}
let spread=0;
for(let [d,poly] of [[3,11],[4,19]]){
 const q=1<<d, enc=protect(2*d), owners=new Map();
 for(let a=0;a<=q;a++)for(let x=1;x<q;x++){
   const y=a===q?x<<d:x|(mul(a,x,d,poly)<<d);
   if(owners.has(y))throw Error('spread');owners.set(y,a);
 }
 let words=[0,...owners.keys()].map(enc);
 for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){
   if(pc(words[i]^words[j])<3)throw Error('distance');
   spread++;
 }
}
console.log({cases,spread});
```
