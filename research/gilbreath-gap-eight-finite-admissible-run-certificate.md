# Gap cap eight: a finite obstruction and a sharp conditional converse

After the [sharp bounds at caps two, four and six](https://github.com/eliottcassidy2000/math/blob/9387f92b30c4ced8e78ede5e6c3358b1af086fee/research/gilbreath-capped-prime-runs-sharp-small-wheel-bounds.md), cap eight separates the elementary prime observations from the finite admissibility calculation. **No actual consecutive-prime run with gaps ≤8 has more than 41 vertices.** There is an admissible 41-vertex offset pattern with every consecutive gap ≤8, so under Dickson's conjecture this is sharp and attained infinitely often. This does not claim an actual 41-prime instance unconditionally.

Take the wheel modulo 2310. Its coprime slots split at gaps >8. An actual run of primes all >43 is a subsequence of one wheel component. For any p from 13 through 41, the subsequence cannot occupy every residue mod p. Search the subsequences with consecutive gaps ≤8, carrying the residue masks along each path. This is a small finite problem, involving named adjacent vertices and their used buckets; retaining only the available slot count would give 43, not 41. One maximizing set of offsets is
    0, 2, 6, 8, 12, 20, 26, 30, 32, 36, 42, 48, 50, 56, 60, 68, 72, 78, 86, 90, 92, 98, 102, 110, 116, 120, 126, 132, 138, 140, 146, 152, 156, 158, 162, 168, 170, 176, 182, 186, 188.
It is admissible at the wheel primes by construction, at primes from 13 through 41 by the masks, and at larger primes by cardinality. Impose private composite guards for the missing offsets, then apply Dickson, as in the [consecutive-run transfer](https://github.com/eliottcassidy2000/math/blob/56a71acff1c51dd2c08a3c004b1d6a0df4d7cd8f/research/gilbreath-wheel-transfer-actual-prime-runs-and-converse.md). For any actual run containing a prime ≤43, all such primes lie in the initial capped cluster, which ends at 113 because the next prime is 127. This initial cluster has 30 vertices.

Deterministic certificate (larger mask primes are included redundantly for the upper bound; they cannot exclude a witness with at most 41 sites):
~~~js
const P=2310,G=8,ps=[13,17,19,23,29,31,37,41,43];
const allowed=Array.from({length:P},(_,i)=>i).filter(i=>[2,3,5,7,11].every(p=>i%p));
const cuts=allowed.flatMap((v,i)=>((allowed[(i+1)%allowed.length]-v+P)%P||P)>G?[i]:[]);
let best=0,w,nodes=0;
for(let c=0;c<cuts.length;c++){
 const s=cuts[c]+1;let e=cuts[(c+1)%cuts.length];if(e<s)e+=allowed.length;
 const R=[];for(let i=s;i<=e;i++)R.push(allowed[i%allowed.length]+P*Math.floor(i/allowed.length));
 if(R.length<=best)continue;
 const M=R.map(a=>ps.map(p=>1n<<BigInt(a%p))), full=ps.map(p=>(1n<<BigInt(p))-1n);
 function dfs(i,mask,z){
   nodes++;
   if(z.length+R.length-1-i<=best)return;
   if(z.length>best){best=z.length;w=z.map(i=>R[i]-R[z[0]]);}
   for(let j=i+1;j<R.length&&R[j]-R[i]<=G;j++){
     const h=mask.map((m,l)=>m|M[j][l]);
     if(h.every((m,l)=>m!==full[l]))dfs(j,h,[...z,j]);
   }
 }
 for(let i=0;i<R.length-best;i++)dfs(i,M[i],[i]);
}
if(best!==41||nodes!==738)throw Error(JSON.stringify({best,nodes}));
for(const p of [2,3,5,7,11,...ps])
 if(new Set(w.map(x=>x%p)).size===p)throw Error('witness');
~~~
The extra mask at 43 is harmless for primes >43; for a run containing 43 the initial cluster argument applies just as for primes ≤41. Thus the unconditional bound does not treat 43 itself as composite. This gives a finite model whose optimum is an unconditional upper bound and conditionally the exact actual-prime bound, not a general solution of prime-tuple existence.
