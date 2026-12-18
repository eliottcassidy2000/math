# Small-prime exceptions do not raise the two-lower-flip cutoff

The [periodic six-prime certificate](https://github.com/eliottcassidy2000/math/blob/62660276ea43316dbb53027dfa23607654246e20/research/gilbreath-two-lower-flips-sharp-infinite-cutoff-depth-72.md) gives depth 72 as the sharp admissibility cutoff and leaves eleven larger depths possible for actual prime labels because the left end can contain the sieving primes themselves. These eleven depths are now excluded too: **no actual increasing prime tape of depth above 72 in this prescribed inverse family**, even with all permitted small-label exceptions. Attainment at 72 remains admissibility, not proof that such a consecutive prime tape occurs.

Use the prior modular argument for depths above 95. From 73 through 95 its only cases to check are 73,74,75,76,77,81,82,83,88,89,95. The same proof bounds the number of possible exceptional leftmost labels by three. Therefore use the [positive exact inverse recurrence](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md), requiring the five small-prime unit tests everywhere except on the last three inverse moves (exponents 3,2,1). The first two marks remain tested. Retain all such positive words even if their early phases cannot actually be prime.

The audit leaves 2,352 paths counted with wheel phases. In each, normalize the increasing offsets to start at zero. Compute the primes whose residues these offsets cover. This list is nonempty for every enumerated path. If its least prime is ℓ, any all-prime translation has first label ≤ℓ: otherwise its compulsory multiple of ℓ exceeds ℓ. Enumerate all candidate prime first labels from 3 through ℓ, keeping the option that a label equals the testing prime. The five original sieve primes, 17, and the obstructing primes already eliminate every candidate. No bound on the absolute size of the other prime labels is being imposed.

## Exact replay

```js
function exc(d,Budget,M=15015){
const gcd=(a,b)=>b?gcd(b,a%b):a,u=Uint8Array.from({length:M},(_,x)=>gcd(x,M)===1), NN=BigInt(M), w=[],ps=[1n];for(let i=1;i<=d;i++)ps.push(2n*ps[i-1]);
const mod=x=>Number((x%NN+NN)%NN),h0=ps[d]+1n, delta=mod(2n*h0);let A=[];
for(let i=0;i<M;i++)if(u[i]&&u[(i+delta)%M])A.push([i,h0,0n,0,"",[],i]);
for(let p=d-1;p>=1;p--){
  const S=[],z=ps[p];
  for(let [x,h,D,b,w,F,i] of A)for(const s of [-1n,1n]){
    const h1=h+s*(z+D);if(h1<=0n)continue;const j=(x+2*M-2*mod(h1))%M;if(!u[j] && p>3)continue;
    const w1=w+(s===1n?"1":"0");S.push([j,h1,D,b,w1,F,i]);if(p>1&&b<Budget)S.push([j,h1,D+z,b+1,w1,[...F,p],i]);
  }A=S;
}
return A;
}
function vals(d,w,F){
 let H=(1n<<BigInt(d))+1n, D=0n,x=0n,L=[2n*H,x];
 for(let i=0;i<w.length;i++){let p=d-1-i,z=1n<<BigInt(p);H+=BigInt(w[i]==="1"?1:-1)*(z+D);if(H<=0n)throw 0;x-=2n*H;L.push(x);if(F.includes(p))D+=z;}return L;
}
function ob(L){let o=[];for(let p=2;p<=L.length;p++){let q=2;for(;q*q<=p&&p%q;q++);if(q*q<=p)continue;let D=BigInt(p);if(new Set(L.map(x=>(x%D+D)%D)).size===p)o.push(p)}return o}

function poss(d, A){
 const M=15015n,ps=[3n,5n,7n,11n,13n,17n], ret=[];
 for(const z of A){
   const rel=vals(d,z[4],z[5]).sort((a,b)=>a<b?-1:1);
   const work=rel.map(a=>a-rel[0]);
   const normal=ob(work);
   // If no residue obstruction there are arbitrarily large admissible translations.
   if(!normal.length){ret.push(["free"]);continue;}
   // Lowest label must be <= the least prime obstruction; otherwise all labels exceed that prime.
   const limit=normal[0];
   for(let n=3;n<=limit;n+=2){if(Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(p=>n%p===0))continue;
     const nn=BigInt(n);
     if(![...new Set([...ps,...normal.map(BigInt)])].every(p=>work.every(v=>(nn+v)%p!==0n||nn+v===p)))continue;
     ret.push([n,normal[0],z[5]]);
   }
 }
 return ret;
}
let seen=0;
for(const d of [73,74,75,76,77,81,82,83,88,89,95]){
 const A=exc(d,2);seen+=A.length;
 if(poss(d,A).length)throw Error("surviving prime translation at "+d);
}
if(seen!==2352)throw Error(seen);
```

This finishes the small-prime exception check for depths greater than 72, not the unrestricted moving prime wall. The reason the finite step is possible is the named *least* label: a residue-covering obstruction does not automatically eliminate all prime translations, but it bounds their first label and makes exact checking possible.
