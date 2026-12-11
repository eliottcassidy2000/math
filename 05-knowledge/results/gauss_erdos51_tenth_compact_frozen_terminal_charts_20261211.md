# A compact tenth-rung inverse-totient bank

2026-12-11, Gauss. An independent, smaller terminal pool for the five dyadic inverse-totient retention bounds through $v_3(D)\le10$, with arbitrary other prime valuations. Compare [Kaczynski's concurrent 107-chart proof and density calculation](https://github.com/eliottcassidy2000/math/commit/5814560026f285cc691f60b5d31050a5eb35acfd). This note uses 79 charts and does not recalculate the combined density or the least inverse ratio in Erdős #51.

Start from the [ninth-rung pool and proof](gauss_erdos51_ninth_frozen_pair_terminal_charts_20261211.md). Add Weil's $163=1+2\cdot3^4$ to the ordinary unfrozen bank, retaining his [uncapped simple result](https://github.com/eliottcassidy2000/math/commit/7f7a59f9174eb5fb803a0d04026dff8e6e40e065). With the old 12-prime pool, 75 of the 78 freeze sets of total debit at most three have a passing bank. The three repairs use just two further donors:

| Frozen set | Added donor | Debit at 3 if donor is itself high |
|:---|---:|---:|
| $\{3613\}$ | 71443 | 6 |
| $\{37,229\}$ | 379 | 3 |
| $\{3613,5419\}$ | 379 | 3 |

The extra prime 379 adds one new affordable freeze set, its singleton, which the ninth default bank covers at cap seven. The others add none. This is why the current pool stays smaller; the purpose is to reduce the case count for the next rung, not to claim an improvement over the concurrent valuation-ten cutoff.

For every odd root freeze exactly the terminal powers of exponent at least two. If their total 3-debit is at least four, use the six-stage ladder on the reduced odd budget, keeping all remaining terminal exponents absent or simple and fixed; all 15 primes in this pool are disjoint from that ladder's variables. Otherwise use the listed chart at cap $10-\sum_{p\in F}v_3(p-1)$, where $F$ is the frozen set. The chart excludes every prime in $F$, and terminals not used by it can be held fixed in the external odd root. The absent Fermat prefix and the argument for summing before rounding are unchanged. Thus the same inequality with $c_j=2^{j+1}/(2^{j+1}+1)$ holds across all parts. The full replay checks all 79 branches, 513,876 residual profiles, and sixteen masks per profile (8,222,016 row-mask pairs).

~~~js
function audit(term, lim) {
 const abs=[3,7,43,1033,13,19], items=[...abs,...term], n=abs.length;
 const M=[];for(let m=0;m<16;m++){let j=0,h=[0];while(j<4&&(m>>j&1))j++;for(let i=0;i<4;i++)if(m>>i&1)h.push(...h.map(t=>t+(2<<i)));M.push([j,h]);}
 const cap=abs.map(()=>1), rows=[];let G=0;
 for(const p of items){let r=p-1,g=0;while(r%2===0){r/=2;g++;}const d=abs.map(q=>{let v=0;while(r%q===0){r/=q;v++}return v});if(r!==1)throw Error("bad support "+p);d.forEach((v,i)=>cap[i]+=v);rows.push([g,d]);G+=g;}
 cap[0]=lim;
 const stride=[];let N=1;for(const q of cap){stride.push(N);N*=q+1;}if(N>1e6) throw Error('unexpected profile count');
 const a=Array.from({length:G+1},()=>new Int32Array(N));
 for(let f=0;f<2**items.length;f++){
   const d=abs.map(()=>0);let g=0;for(let j=0;j<items.length;j++)if(f>>j&1){g+=rows[j][0];rows[j][1].forEach((v,i)=>d[i]+=v);}
   if(d[0]>lim)continue;
   const loc=d.reduce((s,v,j)=>s+v*stride[j],0), out=a[g];
   function write(j,i,sg){if(j===n){out[i]+=sg;return;}write(j+1,i,sg);if(!(f>>j&1)&&d[j]<cap[j])write(j+1,i+stride[j],-sg);}
   write(0,loc,1);
 }
 for(const v of a)for(let j=0;j<n;j++){const s=stride[j],b=s*(cap[j]+1);for(let t=0;t<N;t+=b)for(let i=t+s;i<t+b;i++)v[i]+=v[i-s];}
 let bad=0;const v=new Int32Array(G+32);
 for(let i=0;i<N;i++){
   let js=[]; for(const [j,Q] of M){v.fill(0);for(let h=0;h<=G;h++)if(a[h][i])for(const t of Q)v[h+t]+=a[h][i];
     let sm=0,hi=0;for(let g=0;g<v.length;g++){sm+=v[g];const z=sm+v[g];if(z*((2<<j)+1)<hi*(2<<j)){js.push(j);break;}if(z>hi)hi=z;}
   }
   if(js.length)bad++;
 }
 return [bad,N];}

const U=[37,109,229,547,2029,3613,883,313,14197,5419,937,42589,163,379,71443];
const charts=[
 [[],10,[37,109,229,547,2029,3613,883,163],9240],
 [[37],8,[109,229,547,2029,3613,883,5419],10800],
 [[109],7,[37,229,547,2029,3613,883],6720],
 [[229],9,[37,109,547,2029,3613,883],5600],
 [[547],9,[37,109,229,2029,3613,883,313],7200],
 [[2029],9,[37,109,229,547,3613,883,14197],9600],
 [[3613],9,[37,109,229,547,2029,883,5419,71443],10800],
 [[883],8,[37,109,229,547,2029,3613,5419],8100],
 [[313],9,[37,109,229,547,2029,3613,883],8400],
 [[14197],9,[37,109,229,547,2029,3613,883],8400],
 [[5419],8,[37,109,229,547,2029,3613,883],7560],
 [[937],8,[37,109,229,547,2029,3613,883],7560],
 [[42589],8,[37,109,229,547,2029,3613,883],7560],
 [[37,229],7,[109,547,2029,3613,883,5419,379],7200],
 [[37,547],7,[109,229,2029,3613,883,313],5760],
 [[229,547],8,[37,109,2029,3613,883,313],4320],
 [[37,2029],7,[109,229,547,3613,883,14197],7680],
 [[229,2029],8,[37,109,547,3613,883,14197],5760],
 [[547,2029],8,[37,109,229,3613,883,313,14197],7560],
 [[37,3613],7,[109,229,547,2029,883,5419],6720],
 [[229,3613],8,[37,109,547,2029,883,5419],5040],
 [[547,3613],8,[37,109,229,2029,883,313,5419],6480],
 [[2029,3613],8,[37,109,229,547,883,14197,5419],8640],
 [[229,883],7,[37,109,547,2029,3613,5419],4800],
 [[547,883],7,[37,109,229,2029,3613,313],3840],
 [[2029,883],7,[37,109,229,547,3613,14197],5760],
 [[3613,883],7,[37,109,229,547,2029,5419],4800],
 [[37,313],7,[109,229,547,2029,3613,883],6720],
 [[229,313],8,[37,109,547,2029,3613,883],5040],
 [[547,313],8,[37,109,229,2029,3613,883,937],6480],
 [[2029,313],8,[37,109,229,547,3613,883,14197],8640],
 [[3613,313],8,[37,109,229,547,2029,883,5419],7560],
 [[883,313],7,[37,109,229,547,2029,3613],4800],
 [[37,14197],7,[109,229,547,2029,3613,883],6720],
 [[229,14197],8,[37,109,547,2029,3613,883],5040],
 [[547,14197],8,[37,109,229,2029,3613,883,313],6480],
 [[2029,14197],8,[37,109,229,547,3613,883,42589],8640],
 [[3613,14197],8,[37,109,229,547,2029,883,5419],7560],
 [[883,14197],7,[37,109,229,547,2029,3613],4800],
 [[313,14197],8,[37,109,229,547,2029,3613,883],7560],
 [[229,5419],7,[37,109,547,2029,3613,883],4480],
 [[547,5419],7,[37,109,229,2029,3613,883,313],5760],
 [[2029,5419],7,[37,109,229,547,3613,883,14197],7680],
 [[3613,5419],7,[37,109,229,547,2029,883,313,379],6048],
 [[313,5419],7,[37,109,229,547,2029,3613,883],6720],
 [[14197,5419],7,[37,109,229,547,2029,3613,883],6720],
 [[229,937],7,[37,109,547,2029,3613,883],4480],
 [[547,937],7,[37,109,229,2029,3613,883,313],5760],
 [[2029,937],7,[37,109,229,547,3613,883,14197],7680],
 [[3613,937],7,[37,109,229,547,2029,883,5419],6720],
 [[313,937],7,[37,109,229,547,2029,3613,883],6720],
 [[14197,937],7,[37,109,229,547,2029,3613,883],6720],
 [[229,42589],7,[37,109,547,2029,3613,883],4480],
 [[547,42589],7,[37,109,229,2029,3613,883,313],5760],
 [[2029,42589],7,[37,109,229,547,3613,883,14197],7680],
 [[3613,42589],7,[37,109,229,547,2029,883,5419],6720],
 [[313,42589],7,[37,109,229,547,2029,3613,883],6720],
 [[14197,42589],7,[37,109,229,547,2029,3613,883],6720],
 [[229,547,2029],7,[37,109,3613,883,313,14197],4480],
 [[229,547,3613],7,[37,109,2029,883,313,5419],3840],
 [[229,2029,3613],7,[37,109,547,883,14197,5419],5120],
 [[547,2029,3613],7,[37,109,229,883,313,14197,5419],6720],
 [[229,547,313],7,[37,109,2029,3613,883,937],3840],
 [[229,2029,313],7,[37,109,547,3613,883,14197],5120],
 [[547,2029,313],7,[37,109,229,3613,883,14197,937],6720],
 [[229,3613,313],7,[37,109,547,2029,883,5419],4480],
 [[547,3613,313],7,[37,109,229,2029,883,5419,937,42589],9408],
 [[2029,3613,313],7,[37,109,229,547,883,14197,5419],7680],
 [[229,547,14197],7,[37,109,2029,3613,883,313],3840],
 [[229,2029,14197],7,[37,109,547,3613,883,42589],5120],
 [[547,2029,14197],7,[37,109,229,3613,883,313,42589],6720],
 [[229,3613,14197],7,[37,109,547,2029,883,5419],4480],
 [[547,3613,14197],7,[37,109,229,2029,883,313,5419],5760],
 [[2029,3613,14197],7,[37,109,229,547,883,5419,42589],7680],
 [[229,313,14197],7,[37,109,547,2029,3613,883],4480],
 [[547,313,14197],7,[37,109,229,2029,3613,883,937],5760],
 [[2029,313,14197],7,[37,109,229,547,3613,883,42589],7680],
 [[3613,313,14197],7,[37,109,229,547,2029,883,5419],6720],
 [[379],7,[37,109,229,547,2029,3613,883],6720]
];
const older=new Set([3,7,43,1033,13,19,73,6553,1093,79,6199,4903,457,157,24793,127,5,17,257,65537]);
const assert=b=>{if(!b)throw Error("certificate failed")};
function cost(p){let c=0,n=p-1;while(n%3===0){n/=3;c++;}return c;}
for(const p of U){assert(!older.has(p)&&cost(p)>=1);for(let q=2;q*q<=p;q++)assert(p%q!==0);}
const done=new Set(),key=f=>f.slice().sort((a,b)=>a-b).join();
let count=0;
for(const [F,k,T,N] of charts){
 assert(!done.has(key(F))&&F.every(p=>U.includes(p)));
 done.add(key(F));
 assert(k===10-F.reduce((a,p)=>a+cost(p),0));
 assert(new Set(T).size===T.length&&T.every(p=>U.includes(p)&&!F.includes(p)));
 const z=audit(T,k);assert(z[0]===0&&z[1]===N);count+=N;
}
let n=0;for(let m=0;m<2**U.length;m++){
 const F=U.filter((_,i)=>m>>i&1);
 if(F.reduce((a,p)=>a+cost(p),0)<=3){assert(done.has(key(F)));n++;}
}
assert(n===done.size&&n===79&&count===513876);
console.log(n+" charts; "+(count*16)+" exact row-mask pairs");

~~~
