# The two length-83 residual Collatz tapes can be vetoed before the linked phase check

The [whole-ascent exclusion through 83](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md) left two residual landing-four tapes before its final prime checks. Both can be rejected using **only the old dyadic exponent mark and a carry modulo one new prime each**. Their full ternary phases and the original odd-prime Pell mark need not be computed for these two vetoes.

| Tape | Least dyadic-only veto through 150,000 | Possible squared Pell coordinates | Possible endpoint square test values | Rejected carry residues |
|---|---:|---|---|---:|
| First | 131,071 | 70,302 and 92,265 | 119,289 and 99,099 | 32,767 |
| Second | 51,199 | 16,494 and 10,296 | 6,376 and 17,369 | 12,799 |

All four endpoint values are nonsquares at their respective primes. At 131,071 the unit-group bound is 131,072, and the four old dyadic exponent marks are already the entire projected list. At 51,199 the bound is 51,200 and the mark projects to **1045 and 1432 modulo 2048**, giving 50 allowed exponents. The 50 exponents give just two squared-coordinate values. The two new filters are therefore two quadratic-residue lookups at the carry of any landing-four, length-83, odd-count-54 tape. They can be called as soon as that carry is available in the inverse-tape scan, *before* constructing the exact ternary exponent classes. The residue counts refer to free carry classes, not the proportion of actual tapes removed.

Keeping all the old marks gives a separate sharper prime-size result. The least odd-prime vetoes (away from 2 and 3) are **82,241** and **51,199**, respectively. The least one-prime bank that rejects both is **127,873**, allowing 74 exponent phases per tape. Computing the old linked ledgers is necessary for this particular shared-prime certificate but not for the two early checks above. This changes neither the exact inverse-length cutoff nor existence of the underlying (32,32) pair.

## Exact replay

For a prime with norm-group bound d, each compatible triple of old exponent conditions projects to a coset modulo a divisor of d. The coset is their generalized CRT intersection after replacing each modulus m by gcd(m,d); conversely any exponent in this projected intersection is compatible by the generalized CRT. Jump straight to its first exponent by binary powering and traverse only that coset. The code scans all primes from 5 through 150,000, and stops on the first square in any compatible coset. At this cap every modular multiplication in the replay is exact in JavaScript Number; the original coefficient reductions use BigInt.

```js
const R=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000",7,"1831170876118841513377068579","-1420479009970016803453127799"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-166768661208745275374069499403009994472","x":"170884336048798","Q":"617673396283947","phase":[["253047220945813","411782264189298"],["47156088851164","411782264189298"]],"compatible":[["253047220945813","411782264189298","4920977179","23573"],["253047220945813","411782264189298","4920977179","89109"],["253047220945813","411782264189298","5666050279","23573"],["253047220945813","411782264189298","5666050279","89109"],["47156088851164","411782264189298","13043710528","64920"],["47156088851164","411782264189298","13043710528","130456"],["47156088851164","411782264189298","12298637428","64920"],["47156088851164","411782264189298","12298637428","130456"]]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111",7,"1831170876118841513377068579","-736709488376250926995420608"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-5340846191722606774019764652577861528","x":"182546676450940","Q":"617673396283947","phase":[["50968428116251","411782264189298"],["256859560210900","411782264189298"]],"compatible":[["50968428116251","411782264189298","4920977179","23573"],["50968428116251","411782264189298","4920977179","89109"],["50968428116251","411782264189298","5666050279","23573"],["50968428116251","411782264189298","5666050279","89109"],["256859560210900","411782264189298","13043710528","64920"],["256859560210900","411782264189298","13043710528","130456"],["256859560210900","411782264189298","12298637428","64920"],["256859560210900","411782264189298","12298637428","130456"]]}];
function scan(R,cap){
 const sieve=new Uint8Array(cap+1), primes=[];
 for(let p=2;p<=cap;p++)if(!sieve[p]){if(p>=5)primes.push(p);for(let i=p*p;i<=cap;i+=p)sieve[i]=1;}
 const md=(a,p)=>(a%p+p)%p;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function eg(a,b){let x=1,y=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y];}return x;}
 function crt(a,h,b,k){let g=gcd(h,k);if((b-a)%g)return null;let t=k/g;return [a+h*md((b-a)/g*eg(h/g,t),t),h*t];}
 function pow(a,n,p){let x=1;for(a=md(a,p);n;n=n>>1,a=a*a%p)if(n&1)x=x*a%p;return x;}
 function ring(p){return ([a,b],[c,d])=>[(a*c+6*b*d)%p,(a*d+b*c)%p];}
 function u(n,p,mul){let x=[1,0],v=[5,2];for(;n;n>>=1,v=mul(v,v))if(n&1)x=mul(x,v);return x;}
 function one(R,p){
  const [F,A,B]=[R.F,R.A,R.B].map(x=>Number((BigInt(x)%BigInt(p)+BigInt(p))%BigInt(p)));
  const d=p-(pow(6,(p-1)/2,p)===1?1:-1);
  const marks=R.compatible.map(z=>[[Number(z[0]),Number(z[1])],[Number(z[2]),14755320498],[Number(z[3]),131072]]);
  const ts=new Map;
  for(const z of marks){let a=0,h=1;
   for(const [v,n] of z){let g=gcd(n,d),q=crt(a,h,v%g,g);if(!q)throw Error("compatibility");[a,h]=q;}
   ts.set(a+":"+h,[a,h]);
  }
  const mul=ring(p),bad=[];
  for(const [a,h] of ts.values()){
   let s=mul([1,1],u(a,p,mul)),z=u(h,p,mul);
   for(let j=a;j<d;j+=h,s=mul(s,z)){
    const y=F*((A*(s[1]*s[1]%p)+B)%p)%p;
    if(!y||pow(y,(p-1)/2,p)===1)return null;
    bad.push([j,y]);
   }
  }
  return [p,d,[...ts.values()],bad];
 }
 return R.map(a=>primes.map(p=>one(a,p)).filter(Boolean));
}
const full=scan(R,150000);
const dyadic=((R,cap)=>{function scan(R,cap){
 const sieve=new Uint8Array(cap+1), primes=[];
 for(let p=2;p<=cap;p++)if(!sieve[p]){if(p>=5)primes.push(p);for(let i=p*p;i<=cap;i+=p)sieve[i]=1;}
 const md=(a,p)=>(a%p+p)%p;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function eg(a,b){let x=1,y=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y];}return x;}
 function crt(a,h,b,k){let g=gcd(h,k);if((b-a)%g)return null;let t=k/g;return [a+h*md((b-a)/g*eg(h/g,t),t),h*t];}
 function pow(a,n,p){let x=1;for(a=md(a,p);n;n=n>>1,a=a*a%p)if(n&1)x=x*a%p;return x;}
 function ring(p){return ([a,b],[c,d])=>[(a*c+6*b*d)%p,(a*d+b*c)%p];}
 function u(n,p,mul){let x=[1,0],v=[5,2];for(;n;n>>=1,v=mul(v,v))if(n&1)x=mul(x,v);return x;}
 function one(R,p){
  const [F,A,B]=[R.F,R.A,R.B].map(x=>Number((BigInt(x)%BigInt(p)+BigInt(p))%BigInt(p)));
  const d=p-(pow(6,(p-1)/2,p)===1?1:-1);
  const marks=[23573,64920,89109,130456].map(e=>[[e,131072]]);
  const ts=new Map;
  for(const z of marks){let a=0,h=1;
   for(const [v,n] of z){let g=gcd(n,d),q=crt(a,h,v%g,g);if(!q)throw Error("compatibility");[a,h]=q;}
   ts.set(a+":"+h,[a,h]);
  }
  const mul=ring(p),bad=[];
  for(const [a,h] of ts.values()){
   let s=mul([1,1],u(a,p,mul)),z=u(h,p,mul);
   for(let j=a;j<d;j+=h,s=mul(s,z)){
    const y=F*((A*(s[1]*s[1]%p)+B)%p)%p;
    if(!y||pow(y,(p-1)/2,p)===1)return null;
    bad.push([j,y]);
   }
  }
  return [p,d,[...ts.values()],bad];
 }
 return R.map(a=>primes.map(p=>one(a,p)).filter(Boolean));
}return scan(R,cap);})(R,150000);
if(full[0][0][0]!==82241||full[1][0][0]!==51199||full[0].find(z=>full[1].some(t=>t[0]===z[0]))[0]!==127873)throw Error("linked prime caps");
if(dyadic[0][0][0]!==131071||dyadic[1][0][0]!==51199)throw Error("early prime caps");
const P=14755320499n,K=92064214136n;
for(const [i,p,d,H,V,W] of [[0,131071,131072,131072,[70302,92265],32767],[1,51199,51200,2048,[16494,10296],12799]]){
 const M=new Set([23573,64920,89109,130456].map(e=>e%H)),S=new Set(),r=R[i],q=BigInt(p);
 let a=1,b=1;
 for(let e=0;e<d;e++){if(M.has(e%H))S.add(b*b%p);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 if(a!==1||b!==1||String([...S])!==String(V))throw Error("orbit bank");
 const md=x=>Number((x%q+q)%q),F=BigInt(r.F),ca=BigInt(r.t[6]),co=BigInt(r.t[7]);
 const f=md(F*BigInt(r.A)),g=md(F*ca*K),h=md(16n*F*P);
 const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 let count=0;for(let c=0;c<p;c++)if(V.every(z=>!sq[(f*z+g+h*c)%p]))count++;
 if(count!==W||V.some(z=>sq[(f*z+g+h*md(co))%p]))throw Error("carry gate");
}
```

## Prefix pruning with only the known final odd count

The two carry gates together reject both residual prefixes by length **80** if we impose final odd count 54 and range over all suffixes, even those not known to be integrally legal. At length 79 each prefix has four completions with that count. The two gates reject three completions of the first prefix and two of the second, so neither prefix can be pruned using only this relaxed suffix test at 79. The length-80 case is degenerate but useful: the three remaining moves are all forced even by the final odd count. No assertion about pruning earlier after reimposing other tape constraints is needed.

```js
const maker=(i,p,V)=>{
 const q=BigInt(p), md=x=>Number((x%q+q)%q),F=BigInt(R[i].F),ca=BigInt(R[i].t[6]),P=14755320499n;
 const a=md(F*BigInt(R[i].A)),b=md(F*ca*92064214136n),d=md(F*16n*P);
 const S=new Uint8Array(p);for(let j=0;j<p;j++)S[j*j%p]=1;
 return c=>V.every(y=>!S[(a*y+b+d*md(c-7n*3n**54n))%p]);
};
const gates=[maker(0,131071,[70302,92265]),maker(1,51199,[16494,10296])];
function prefix(w,z){
 let c=-14n,h=0;for(const bit of w.slice(1,z)){c*=2n;if(bit==="1")c-=3n**BigInt(h++);}
 let n=0,r=0;
 function go(j,h,c){if(h>54||h+83-j<54)return;
   if(j===83){n++;if(gates.some(f=>f(c)))r++;return;}
   go(j+1,h,2n*c);go(j+1,h+1,2n*c-3n**BigInt(h));}
 go(z,h,c);return [n,r];
}
if(String(R.flatMap(t=>[prefix(t.t[4],79),prefix(t.t[4],80)]))!=="4,3,1,1,4,2,1,1")throw Error("prefix");
```

## Fewer dyadic exponent bits, and improved prefix depths 78 and 75

For the two dyadic-only prime checks the exact minimum precisions are **16 bits at 131,071** and **10 bits at 51,199**. The missing bit in each case can be dropped without changing the two possible squared-coordinate values. Reducing by one more bit restores a square phase. In fact no prime from 5 through 150,000 makes a dyadic-only cut with fewer bits for either tape. This bounds dyadic-only reads at that prime cap; the other published primes trade dyadic bits against ternary or integrality data.

Reimpose the original 20-bit endpoint screen but continue to omit all ternary phase information from the two new prime lookups. For final odd count 54, both named branches now cut earlier: at prefix **78** for the first and **75** for the second. At depths 77 and 74 the suffixes `001011` and `101101011` respectively pass the relaxed checks. If every possible final odd count is included, both cut at **79**; at 78 the odd-count-53 suffixes `01000` and `01011` pass. These are sharp prefix depths for the stated bank and relaxation, not lower bounds on all possible arithmetic screens.

```js
{
const G=[{"p":131071,"d":131072,"S":[70302,92265],"rawCarry":73637,"accept":98304,"reject":32767,"endpoint":[119289,99099],"verify":true},{"p":51199,"d":51200,"S":[16494,10296],"rawCarry":28299,"accept":38400,"reject":12799,"endpoint":[6376,17369],"verify":true}];
const P=14755320499n,K=92064214136n,J=3n**20n,M=1n<<20n;
function mod(a,m){return (a%m+m)%m}
function inv(a,b){let orig=b,x=1n,y=0n;for(;b;){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}return mod(x,orig);}
const Sq=new Uint8Array(Number(M));for(let j=0n;j<M;j++)Sq[Number(j*j%M)]=1;
const del=27n*2n**17n;const banks=G.map(({p,S})=>{
 let q=BigInt(p), sq=new Uint8Array(p);for(let j=0;j<p;j++)sq[j*j%p]=1;
 return [q,S,sq];
});
const MM=[];
for(let h=0;h<=83;h++){let Q=3n**BigInt(h),ca=27n*(2n**83n+Q),F=Q*16n*P;
 MM.push([Q,inv(Q,M),banks.map(([p,S,sq])=>[Number(p),S,sq,Number(8n*J*ca*F%p),Number(ca*K*F%p),Number(16n*P*F%p)])]);
}
function scan(w,z,count){
 let h=0,c=-14n;for(const bit of w.slice(1,z)){c*=2n;if(bit==="1")c-=3n**BigInt(h++);}
 let out=[];
 function go(i,h,c,s){
  if(count!==null&&(h>count||h+83-i<count)||h+83-i<53)return;
  if(i<83){go(i+1,h,2n*c,s+"0");go(i+1,h+1,2n*c-3n**BigInt(h),s+"1");return;}
  let [Q,i3,B]=MM[h],co=c-7n*Q,x=co*i3;
  if(!Sq[Number(mod(x,M))]&&!Sq[Number(mod(x+del,M))])return;
  for(const [p,S,sq,a,b,d] of B)if(!S.some(y=>sq[(a*y+b+Number(mod(co,BigInt(p)))*d)%p]))return;
  out.push([h,s]);
 }go(z,h,c,"");return out;
}
for(const [i,d,tail,e,tail2] of [[0,78,"001011",79,"01000"],[1,75,"101101011",79,"01011"]]){
 const w=R[i].t[4];
 if(scan(w,d,54).length||!scan(w,d-1,54).some(([h,s])=>h===54&&s===tail))throw Error("fixed odd count");
 if(scan(w,e,null).length||!scan(w,e-1,null).some(([h,s])=>h===53&&s===tail2))throw Error("all odd counts");
}
}
```

For the bit minima, in the first replay replace the dyadic-only marks by
`[23573,64920,89109,130456].map(e=>[[e % 2**bits, 2**bits]])`.
At bits 15 and 9 the corresponding tape has no veto at any scanned prime; at bits 16 and 10 the first vetoes are 131071 and 51199 respectively. Monotonicity in bit precision rules out every lower setting.
