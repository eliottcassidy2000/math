# Prime sieve at the induced ten-cycle cap, and a twelve-site exclusion

[Littlewood's sharp ten-site cap](https://github.com/eliottcassidy2000/math/blob/4a643f2951e17aaeea315c46b5185e7ca63e57b0/research/littlewood-gilbreath-ranked-shores-sharp-induced-cycle-gap-caps.md) is 108. A different enumeration recovers the single all-wheel half-gap word up to reversal:
```
(6,6,54,54,49,42,36,12,12)
```
The only prime tuples of that shape or its reverse ending by 10⁹ start at **979152509** and **715144169**, respectively. They contain 25 and 20 additional prime sites, so neither is consecutive. **An induced rainbow C12 on twelve consecutive odd primes needs an ordinary prime gap of at least 134**, and no all-wheel-admissible modular configuration exists through cap 132. The C12 result is a lower bound, not a claimed sharp cap. Neither result establishes an unbounded wall statement.

## Why project a shore, without losing inducedness?

The same odd-guard and mod-3 argument as the [eight-site census](https://github.com/eliottcassidy2000/math/blob/977aefaa88ee895f418d2b9b3852905a9b2af41f/research/gilbreath-induced-eight-cycle-sharp-gap-cap-122.md) puts each shore in a single mod-six class, with distinct shore classes. Thus enumerate the left shore L from its k−1 gaps divisible by six and enumerate the marked right endpoint H. Its residue mod six determines every right site. Write Lmax for the last left site and R for right internal span. Reversal allows R≤Lmax, so H≤2Lmax+cap. The midpoint must be strictly between the two shores. A candidate right site is immediately disqualified if it sees anything other than two prime lengths exceeding H/2 into the fixed left shore; this ensures inducedness, not just selection of a cycle from a denser graph.

Replace each legal right column by the edge joining its two left neighbors; store both prime labels and the right-site address. Choose k such columns in allowed right-gap order, including H. The projected graph must be a connected degree-two graph on k sites, and the original two labels on each chosen column must be globally distinct. This is equivalent to the original induced rainbow C₂ₖ; repeated projected edges cannot be used for k≥3. Check missing wheel residues after choosing the columns. This avoids searching pairs of complete shore embeddings.

For actual primes, the only odd-prime window touching 3 begins at 3 and its span is too small to hold 2k eligible distinct prime guards for k=5 or 6. The complete replay at half cap 54 for k=5 and 66 for k=6 follows. The two directed ten-site words admit only one starting phase each mod 210, namely 209 and 89. After primes ≤67 the phase counts are 11386 and 11313; all final prime claims can be verified by ordinary trial division.

```js
function scan(k,cap){
 const maxH=(2*k-1)*cap,pr=new Uint8Array(maxH+1);pr.fill(1,2);
 for(let p=2;p*p<=maxH;p++)if(pr[p])for(let q=p*p;q<=maxH;q+=p)pr[q]=0;
 const P=[3,5,7,11,13,17].filter(p=>p<=2*k);
 const V=[0],sel=[],out=[];let best=cap,tested=0,banks=0,scanned=0;
 function left(i,m){
 if(i<k){for(let g=6;g<=best;g+=6){V.push(V.at(-1)+g);left(i+1,Math.max(m,g));V.pop();}return;}
 if(m>best)return;
 const L=V.at(-1),total=(1<<k)-1;
 const minimum=19;
 for(let H=Math.max(minimum,2*L+1,L+1+6*(k-1));H<=2*L+best;H++){
  if(H%6!==1&&H%6!==5)continue; // require R<=L to select one orientation
  const h=H>>1;
  let end=0,deg=0;
  for(let i=0;i<k;i++)if(H-V[i]>h&&pr[H-V[i]]){end|=1<<i;deg++;}if(deg!==2)continue;
  let lo=Math.max(h+1,H-L),hi=L+best,cols=[];
  lo+=((H-lo)%6+6)%6;
  if(lo>hi)continue;
  // rightmost H is forced; enumerate all other columns that have exactly two edges.
  for(let y=lo;y<H;y+=6){let m=0,d=0,A=-1,B=-1;
    for(let j=0;j<k;j++)if(y-V[j]>h&&pr[y-V[j]]){
      m|=1<<j;if(d===0)A=y-V[j];if(d===1)B=y-V[j];if(++d>2)break;
    }
    if(d===2)cols.push([y,m,A,B]);
  }
  if(cols.length<k-1)continue;
  banks++;
  const degs=Array(k).fill(0),used=new Set(),adj=Array(k).fill(0);
  for(let j=0;j<k;j++)if(end>>j&1){degs[j]++;used.add(H-V[j]);adj[j]|=end^(1<<j);}
  function go(i,kLeft,prev,mx){
    if(kLeft===0){
      if(H-prev>best)return;if(degs.some(x=>x!==2))return;
      let seen=1;for(let j=0;j<k;j++)for(let t=0;t<k;t++)if(seen>>t&1)seen|=adj[t];
      if(seen!==total)return;
      const v=[...V,...sel,H],M=Math.max(mx,H-prev);
      if(P.some(p=>new Set(v.map(x=>x%p)).size===p))return;
      if(M>best)return;if(M<best){best=M;out.length=0;}
      out.push({gaps:v.slice(1).map((x,i)=>x-v[i]),v,H});return;
    }
    for(;i<=cols.length-kLeft;i++){const [y,m,a,b]=cols[i],gap=y-prev;
      if(gap>best)break;if(H-y>kLeft*best||used.has(a)||used.has(b))continue;
      let l=0,r=k-1;while(!(m>>l&1))l++;while(!(m>>r&1))r--;
      if(degs[l]===2||degs[r]===2||(adj[l]>>r&1))continue;
      degs[l]++;degs[r]++;adj[l]|=1<<r;adj[r]|=1<<l;used.add(a);used.add(b);sel.push(y);tested++;
      go(i+1,kLeft-1,y,Math.max(mx,gap));
      sel.pop();used.delete(a);used.delete(b);adj[l]^=1<<r;adj[r]^=1<<l;degs[l]--;degs[r]--;
    }
  }
  go(0,k-1,L,m);
  scanned++;
 }
 }
 left(1,0);return {k,cap,best,out,tested,banks,scanned};
}
console.log(scan(5,54),scan(6,66));
```

```js
function check(off){
const H=542,B=10**9,P=[];for(let j=2;j<=67;j++)if(!P.some(p=>p*p<=j&&j%p===0))P.push(j);
function trial(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function prime(n){
 if(n<2)return false;for(const p of P){if(n===p)return true;if(n%p===0)return false;}
 let N=BigInt(n), d=N-1n,s=0;while(!(d&1n)){d/=2n;s++;}
 for(let a of [2n,3n,5n,7n,11n]){let b=1n,k=d;for(;k;k/=2n,a=a*a%N)if(k&1n)b=b*a%N;
  if(b===1n||b===N-1n)continue;let Q=false;for(let i=1;i<s;i++){b=b*b%N;if(b===N-1n){Q=true;break;}}
  if(!Q)return false;
 }return true;
}
const R=Array.from({length:210},(_,r)=>r).filter(r=>off.every(z=>[2,3,5,7].every(p=>(r+z)%p))),Q=P.filter(p=>p>7);
const output=[];
for(const r of R){
 const a=Q.map(p=>Uint8Array.from({length:p},(_,t)=>+off.every(z=>(r+210*t+z)%p)));
 let h=1,v=[0];for(let i=0;i<4;i++){const p=Q[i],w=[];for(const s of v)for(let t=s;t<h*p;t+=h)if(a[i][t%p])w.push(t);h*=p;v=w;}
 let screened=0,tuple=0,closest=null;const exact=[];
 for(const s of v)for(let t=s;t<=Math.floor((B-H-r)/210);t+=h){
  const n=210*t+r;if(n<=67)continue;let j=4;for(;j<Q.length&&a[j][t%Q[j]];j++);
  if(j!==Q.length)continue;screened++;if(!off.every(x=>prime(n+x))||!off.every(x=>trial(n+x)))continue;tuple++;
  let extra=0;for(let x=2;x<H;x+=2)if(!off.includes(x)&&prime(n+x)&&trial(n+x))extra++;
  if(extra===0)exact.push(n);if(closest===null||extra<closest[0])closest=[extra,n];
 }
 output.push([r,screened,tuple,closest,exact]);
}
const z=[];for(let x=3;x<=609;x+=2)if(trial(x))z.push(x);const small=[];
for(let i=0;i+9<z.length&&z[i]<=67;i++)if(off.every((x,j)=>z[i+j]===z[i]+x))small.push(z[i]);
return {off,output,small};}
const a=[0,12,24,132,240,338,422,494,518,542];console.log(check(a),check(a.map(x=>542-x).reverse()));
```

At 108 Dickson would still realize the word consecutively after preblocking unwanted sites, as for the six- and eight-site words; the finite sieve does not imply nonoccurrence at larger starts.
