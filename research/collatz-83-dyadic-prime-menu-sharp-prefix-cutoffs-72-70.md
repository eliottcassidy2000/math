# The dyadic-only prime menu prunes the two length-83 branches at 72 and 70

For the two residual tapes of the [fixed (32,32) ascent](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md), use the usual endpoint dyadic-square guard and **all odd primes from 5 through 150,000**, but no ternary phase mark and no original odd-prime Pell mark. Then the shortest pruning prefixes are **72 and 70**, both for fixed final odd count 54 and for all odd counts satisfying the slope bound. This improves the [single-prime dyadic-only cutoffs](https://github.com/eliottcassidy2000/math/blob/6ba9c823d71ce4479c0c58ceea89affb1d01fd5b/research/collatz-83-dyadic-only-prime-prefix-cutoffs-78-75.md) within the named suffix experiment, without raising the overall cutoff.

| Tape, odd-count rule | Earliest cut | Suffixes passing the dyadic-square guard at the cut | Previous depth: suffixes passing every tested prime |
|---|---:|---:|---|
| First, fixed 54 | 72 | 53 | 1 of 130 |
| First, free | 72 | 166 | 1 of 412 |
| Second, fixed 54 | 70 | 44 | 2 of 159 |
| Second, free | 70 | 170 | 3 of 550 |

The predecessor survivors are `101111100000` (54 odds) on the first branch; `10101011101011` and `11011110001011` (54) on the second, plus `11011110110000` (53) if counts are free. These survive the relaxation, not necessarily the integer tape. At the cutting depths the **least sufficient prime ceilings** are 131,071 and 51,199 respectively under either odd-count rule: the largest of the least veto primes across the eligible suffixes equals the stated ceiling. The proof does not claim those single primes by themselves cut at the earlier depths.

For an odd prime take the full norm-one group bound d. Project each old dyadic exponent mark to gcd(d,2^17). Start the sequence at that class's least representative and step by the projected modulus, visiting every compatible exponent. For each suffix and prime a single square-producing exponent suffices to *pass* that prime, as in the original dyadic-only gate. Prune a suffix only if some prime rejects all its exponent choices. This retains the shared suffix while allowing different exponents at different primes; it is a safe relaxation even without a cross-prime glue test. The transition and the prior endpoint guard are from the [linked two-prime prefix ledger](https://github.com/eliottcassidy2000/math/blob/8103fb80f6d8f1e75625f3f460f1568c363f8d57/research/collatz-fixed-ascent-83-shortest-two-prime-prefix-vetoes.md). The [fixed-seam bank](https://github.com/eliottcassidy2000/math/blob/8853842f1a7f95d962b31045e522cc129e52ca7f/research/collatz-fixed-32-pair-length83-two-minimal-phase-vetoes.md) suggested dropping marks before pricing the suffix scan, and the [late-sieve offset example](https://github.com/eliottcassidy2000/math/blob/cc76724a078c2d55d614538c71dc278d4ce82ec0/research/gilbreath-756-776-sharp-post199-shared-composite-offset-bank.md) suggests pricing the resulting common prime menu separately. This proof does not yet quantify throughput in a full-width sharder.

```js
const result=(()=>{

const v_mod=(v,n)=>(v%n+n)%n;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("v_inv");return v_mod(u,m);};
const D=16n,A=27n,R=2944409909n,J=3n**20n,P=14755320499n,K=92064214136n,E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
function g(a,b){while(b)[a,b]=[b,a%b];return a}
function make(p,d,t){
 let q=3**(t+1), bucket=Array.from({length:q},()=>[]), pairs=E.flatMap(e=>S.filter(s=>(e-s)%2===0).map(s=>[e,s]));
 let D1=g(N,d),D2=g(131072,d), d3=2*3**t, eff=g(d,d3); 
 let orbit=[],a=1,b=1,u=1,v=1;
 for(let e=0;e<d3;e++){orbit.push(v*v%q);[u,v]=[(5*u+12*v)%q,(2*u+5*v)%q];}
 if (u!==1||v!==1)throw Error('3 period');
 // Exponents must agree modulo 2 as well as the public marks. Group by p-phase and enumerate each possible q-phase.
 let by=Array.from({length:eff},()=>[]);
 orbit.forEach((x,e)=>by[e%eff].push(x));
 for(let j=0;j<eff;j++)by[j]=[...new Set(by[j])];
 let phase=0;
 for(let e=0;e<d;e++){
 if(pairs.some(([r,s])=>(e-r)%D1===0&&(e-s)%D2===0)){
   phase++;for(let x of by[e%eff])bucket[x].push([e,b*b%p]);
 }
 [a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 if(a!==1||b!==1)throw Error('p period');
 let sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return {p,d,q,t,bucket,phase,eff,D1,D2,sq};
}
function check(BK,L,h,c){
 let H=3n**BigInt(h), ca=A*(2n**BigInt(L)+H),co=c-7n*H;
 let w=ca*R+D*co; if(w%(A*J))throw Error('unpinned');const q=BigInt(BK.q);
 let z=v_mod(-w/(A*J)*v_inv(ca/A,q),q);
 let x=Number(v_mod(((P*R-K)/J+P*z)*v_inv(8n,q),q)), p=BigInt(BK.p);
 let F=H*D*P,u=Number(v_mod(F*8n*J*ca,p)),v=Number(v_mod(F*(ca*K+D*co*P),p));
 return [x,BK.bucket[x].map(([e,y])=>[e,(u*y+v)%BK.p]),BK.bucket[x].some(([e,y])=>BK.sq[(u*y+v)%BK.p])];
}

const rr=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000"]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"]}];

const B1=make(82241,82242,3),B2=make(139969,139968,7);
const pow3=Array.from({length:90},(_,i)=>3n**BigInt(i));
function dyad(L,h,c){
 const H=pow3[h],ca=27n*(2n**BigInt(L)+H),co=c-7n*H;
 if(!co)throw Error("zero");let v=0;for(let a=co;!(a&1n);a>>=1n)v++;
 for(let k=7;k<=Math.max(7,Math.floor((v+9)/3));k++){
  let t=3*k-4,N=t+3;
  let z=(ca*(1n<<BigInt(t))+co)&((1n<<BigInt(N))-1n);if(!z)return true;
  let s=0;while(!(z&1n)){s++;z>>=1n;}if(!(s%2)&&(z*H&((1n<<BigInt(Math.min(3,N-s)))-1n))===1n)return true;
 }return false;
}

const cap=150000,sv=new Uint8Array(cap+1),ps=[];for(let p=2;p<=cap;p++)if(!sv[p]){if(p>=5)ps.push(p);for(let i=p*p;i<=cap;i+=p)sv[i]=1;}
const md=(a,p)=>(a%p+p)%p;
function pow(a,n,p){let x=1;for(a=md(a,p);n;n=n>>1,a=a*a%p)if(n&1)x=x*a%p;return x;}
function mul([a,b],[c,d],p){return [(a*c+6*b*d)%p,(a*d+b*c)%p];}
function eu(n,p){let a=[1,0],b=[5,2];for(;n;n>>=1,b=mul(b,b,p))if(n&1)a=mul(a,b,p);return a;}
const meta=ps.map(p=>{const d=p-(pow(6,(p-1)/2,p)===1?1:-1),g0=g(d,131072),e=[...new Set(S.map(s=>s%g0))];return [p,d,g0,e,e.map(x=>mul([1,1],eu(x,p),p)),eu(g0,p)];});
const cache=new Map;
function smallest(h,c){const key=h+':'+c;if(cache.has(key))return cache.get(key);
 const H=pow3[h],F=16n*H*P,a=27n*((1n<<83n)+H),b=c-7n*H,U=F*8n*J*a,V=F*(a*K+16n*b*P);
 for(const [p,d,g0,e,star,step] of meta){const q=BigInt(p),u=Number(v_mod(U,q)),v=Number(v_mod(V,q));let ok=false;
 for(let i=0;i<e.length&&!ok;i++){let z=star[i];for(let n=e[i];n<d;n+=g0){const R=(u*(z[1]*z[1]%p)+v)%p;if(!R||pow(R,(p-1)/2,p)===1){ok=true;break;}z=mul(z,step,p);}}
 if(!ok){cache.set(key,p);return p;}}
 cache.set(key,null);return null;}
function run(w,j,fixed){let h=0,c=-14n;
 for(let i=1;i<j;i++){c*=2n;if(w[i]==="1")c-=pow3[h++];}
 const L=[];function dfs(k,h,c,s){if((fixed&&(h>54||h+k<54))||h+k<53)return;
 if(!k){if(dyad(83,h,c))L.push([s,h,smallest(h,c)]);return;}
 dfs(k-1,h,2n*c,s+"0");dfs(k-1,h+1,2n*c-pow3[h],s+"1");}
 dfs(83-j,h,c,"");return L;}
const out=[];
for(const [i,f] of [[0,true],[0,false],[1,true],[1,false]]){
 const rows=[];for(let j=80;j>=69;j--){const L=run(rr[i].t[4],j,f);rows.push([j,L.length,L.filter(x=>x[2]===null).length,L]);if(L.some(x=>x[2]===null))break;}
 out.push([i,f,rows]);}
return out;

})();
const want=[[72,53,130,1,131071],[72,166,412,1,131071],[70,44,159,2,51199],[70,170,550,3,51199]];
const R=result.map(([i,f,Q])=>{const a=Q.at(-2),b=Q.at(-1);if(a[2]||b[0]!==a[0]-1)throw Error('cut');return [a[0],a[1],b[1],b[2],Math.max(...a[3].map(x=>x[2]))];});
if(JSON.stringify(R)!==JSON.stringify(want))throw Error(JSON.stringify(R));
```
