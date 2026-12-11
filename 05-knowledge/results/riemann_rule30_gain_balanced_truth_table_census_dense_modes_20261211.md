# Random gains kill nearly all late Rule 30 modes with a constant row probability

At cyclic width eight and times 16–55, call a mask tuple **covered by the argument** if all five time residues mod 5 occur in its active support and one residue contains at least five active times. This class excludes less than \(2.711\cdot10^{-19}\) of all mask tuples. Every member has at least a 0.0161 chance of getting an exact zero Walsh factor in one random gain row. Consequently an existential bank of **13,700 rows** kills every mode in this class simultaneously. The sparse exceptional modes are **not** certified by this bank, so this is not a smaller upper bound for exact 40-way uniformity.

This extends the [residue-kernel argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796976095525169) by counting many balanced truth tables rather than selecting one.

## Dense supports span the full 45 dimensions

The 51 attractor states at time 16 are weighted by their 256-seed multiplicities. Let \(V\) be the binary span of all output-coordinate truth tables on these states. The exact ranks are \(\dim V=45\) and \(\dim V|_{\mathrm{long}}=39\), where the long cycle has length 40. Restricted to that cycle, each residue has an 8-dimensional span independent of the choice of any one time in the residue, because advancing five ticks is cyclic rotation of the output bits. Every subset of five or more times in one residue spans the full 14 dimensions for that residue. Its kernel under long-cycle restriction has dimension six, so already exhausts the kernel for V. Thus a support in the stated class gives exactly V.

Let \(V_{\neg j}\) be the span after removing every time from residue j. For a balanced truth table \(z\notin\bigcup_j V_{\neg j}\), any singleton residue is automatically safe: its only mask cannot be zero in **any** representation of z on the active support. In a nonsingleton residue \(S\), the masks can vary along that residue's own kernel without changing z. For each \(i\in S\) the projection of that local kernel onto block i has dimension \(8-\mathrm{rank}(S)+\mathrm{rank}(S-\{i\})\). The replay checks that the sum of possible zero-block probabilities is at most 3/32 for every nonsingleton set in every class. This bound applies in every coset of the local kernel. Condition the fiber for z on a coset of the product of these five disjoint local kernels; the residues now vary independently. The all-nonzero fraction is at least \((29/32)^5\) in every coset. This product uses disjoint coordinate kernels, not an independence assumption about unconditioned blocks.

## Exact count by syndrome

A truth table is balanced if its ones have total seed multiplicity 128. Row-reduce each span to get its parity-check columns. A weighted subset sum over the 51 states tracks total seed mass and the binary syndrome. The coefficient at (128,0) is the exact balanced count. For V this gives 965,258,875,691; for the five subspaces \(V_{\neg j}\) it gives 7,541,009,186; 7,541,437,206; 7,541,333,910; 7,541,229,158; and 7,541,311,702. Thus at least 927,552,554,529 balanced truth tables have no singleton obstruction.

Uniform masks with zeros allowed give each truth table in V probability \(2^{-45}\). Conditioning these masks to be nonzero in the active times only increases the lower bound for the joint event of balanced truth table and all blocks nonzero. A uniform random nonzero gain independently at each time gives exactly that conditioned mask law for any nominated active mask tuple. The single-row success probability therefore exceeds 0.0161. The probability that any of fewer than \(2^{320}\) nominated modes in the class avoids all 13,700 independent gain schedules is strictly less than one, using \(\log(1-p)\le-p-p^2/2\). These gain schedules are chosen before the independent input rows are sampled.

For the exception count, five missing-residue events cost at most \(5/256^8\). The probability that every group has at least four inactive times is at most \((\binom84/256^4)^5\). Both estimates count mask tuples, not the total residual Walsh mass, so no total-variation statement follows from this fraction alone.

## Exact replay (JavaScript)

```js
const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

let f=Uint8Array.from({length:N},(_,i)=>i);for(let j=0;j<16;j++)f=f.map(step);
const H=Array(N).fill(0);f.forEach(x=>H[x]++);
const st=H.flatMap((c,x)=>c?[x]:[]), val=st.map(x=>H[x]), Z=st.length;
const bit=(x,j)=>Number(x>>BigInt(j)&1n);
const vectors=[];let state=st.slice();for(let t=0;t<40;t++){
 vectors.push(Array.from({length:8},(_,i)=>state.reduce((s,x,j)=>s|(BigInt(x>>i&1)<<BigInt(j)),0n)));state=state.map(step);
}
function echelon(v){
 const b=Array(Z).fill(0n);for(let a of v)for(let j=Z-1;j>=0;j--)if(bit(a,j)){
  if(b[j])a^=b[j];else{b[j]=a;break;}
 }
 for(let j=0;j<Z;j++)if(b[j])for(let k=j+1;k<Z;k++)if(bit(b[k],j))b[k]^=b[j];
 return b;
}
const rank=x=>echelon(x).filter(Boolean).length;
const groups=[];
for(let j=0;j<5;j++){
 const T=Array.from({length:8},(_,i)=>j+5*i), G=T.map(t=>vectors[t]).flat();
 const R=rank(G), stats=Array.from({length:9},()=>({r:99,spaces:new Set()}));
 for(let m=1;m<256;m++){
  const q=T.filter((_,i)=>m>>i&1), b=echelon(q.flatMap(t=>vectors[t]));const s=stats[q.length];s.r=Math.min(s.r,b.filter(Boolean).length);s.spaces.add(String(b));
 }
 groups.push({j,R,stats:stats.slice(1).map(({r,spaces})=>[r,spaces.size])});
}

function count(v) {
 const bas=echelon(v), free=bas.flatMap((x,i)=>x?[]:[i]), L=1<<free.length;
 const sy=bas.map((x,j)=>free.reduce((s,i,k)=>s|((x?bit(x,i):+(j===i))<<k),0));
 const dp=new Float64Array(129*L);dp[0]=1;
 for(let j=0;j<Z;j++)for(let w=128;w>=val[j];w--){
  const now=w*L, prev=(w-val[j])*L, mask=sy[j];
  for(let c=0;c<L;c++)dp[now+c]+=dp[prev+(c^mask)];
 }
 return [Z-free.length,dp[128*L]];
}
const full=count(vectors.flat()), exceptions=Array.from({length:5},(_,i)=>count(vectors.filter((_,t)=>t%5!==i).flat()));
const lower=full[1]-exceptions.reduce((s,a)=>s+a[1],0);
const p0=lower/2**45*(29/32)**5;
const n0=Math.ceil(-320*Math.log(2)/Math.log1p(-p0));
const fail=5*(1/256)**8+((70)*(1/256)**4)**5;
text({full,exceptions,lower,p0,n0,fail});

const Long=[];for(let x=131;!Long.includes(x);x=step(x))Long.push(x);
const m=st.reduce((v,x,i)=>v|(BigInt(Long.includes(x))<<BigInt(i)),0n);
if(Long.length!==40||rank(vectors.flat().map(x=>x&m))!==39)throw Error("long rank");
let tested=0;
for(let j=0;j<5;j++){
 const T=Array.from({length:8},(_,i)=>j+5*i);
 const U=T.flatMap(t=>vectors[t]);
 if(rank(U)!==14||T.some(t=>rank(vectors[t].map(x=>x&m))!==8))throw Error("single residue");
 const R=Array.from({length:256},(_,s)=>rank(T.filter((_,i)=>s>>i&1).flatMap(t=>vectors[t])));
 for(let s=1;s<256;s++)if((s&(s-1))!==0){
   let k=0, fail256=0;
   for(let i=0;i<8;i++)if(s>>i&1){k++;fail256+=2**(R[s]-R[s^(1<<i)]);}
   if(fail256>24||k>=5&&R[s]!==14)throw Error("group pressure");
   tested++;
 }
}
if(tested!==1235||full[0]!==45||full[1]!==965258875691||
 String(exceptions.map(a=>a[1]))!=="7541009186,7541437206,7541333910,7541229158,7541311702"
 ||exceptions.some(a=>a[0]!==38)||lower!==927552554529||p0<=0.0161||fail>=2.711e-19)
 throw Error("spectrum count");

```
