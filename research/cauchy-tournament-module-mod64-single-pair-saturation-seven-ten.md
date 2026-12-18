# Actual single-pair contextual saturation modulo 64 at sizes seven through ten

At modulus 64, the [three-read theorem](https://github.com/eliottcassidy2000/math/blob/e4ad3dc5596d3c0577c2fcb162b885045b2208fd/research/tournament-module-mod32-two-reads-mod64-new-cycle-bit.md) gives a new bit beyond the first two module readings. One actual equal-size pair realizes every compatible difference at orders **7, 8, 9 and 10**: the counts are **1,024, 512, 1,024, 512**. At order six there are only **162 actual differences** out of the **256 generated** by them. Through order five the actual counts are 1,1,3,5,35. This extends the [mod-32 saturation census](https://github.com/eliottcassidy2000/math/blob/b60fb17be9d85b9f4f8e7cd9c56ed1eb9abfa673/research/tournament-module-mod32-single-pair-saturation-all-sizes.md). The counts independently agree with [Euler’s saturation replay](https://github.com/eliottcassidy2000/math/blob/50560fbe85e70bd3b3edb7544ada13ebf80e9190/research/tournament-module-mod64-odd-difference-saturation.md). At sizes eight, nine and ten, compact certificates need only 38, 59 and 36 modules respectively; no optimal bank-size claim is made. The result uses single pairs, and the extension to every size above ten is not claimed.

## Coordinates and upper bounds

Let H,P₂,P₃ be the counts of unordered path covers with one, two, or three paths. Write C for the cycle-compression polynomial; C(1)=H and C(2)=2(H+P₂). At fixed size take the differences of H and C(2) mod 64, and the XOR of the new cycle bit. By the three-read theorem this is a complete contextual difference signature. Instead of computing a cycle list, the replay uses bit 3 of P₃+P₂ (odd size) or P₃−P₂+H (even size) modulo 16. The fixed-size Stirling contribution can switch every bit by one common value, which cancels in XOR; the new-bit congruences guarantee that lower three bits are fixed and no carry is lost.

Rédei's parity gives 32 possible H differences. The compression expansion assigns a nonempty c-cycle packing of contracted order a the contribution 2^(c+a) to C(2); a has the parity of the original size and is at least one. Thus the second difference is a multiple of 4 in odd size and of 8 in even size. The last bit has at most two values. This gives upper bounds 32·16·2=1,024 and 32·8·2=512. Equality from a finite sample is therefore a full existence certificate, not a statistical extrapolation.

## Exact replay

Through six, use every isomorphism class. Every seven-tournament occurs, up to relabeling, among all one-vertex extensions of the 56 six-vertex representatives. At sizes eight to ten the following compact lists of exact masks already hit every possible difference, which is all the larger-size proof needs. Neither random coverage probabilities nor floating-point computations enter the certificate: the shift generator simply supplies a compact deterministic list of masks. All path counts and masks in the indicated size range fit the stated integer types. The replay also closes the generated subgroup at size six to verify the 162-versus-256 comparison.

```js


function f(n,id){
 const N=1<<n,p=Array.from({length:N},()=>new Uint16Array(n)),H=new Uint32Array(N),a=Array(n).fill(0);
 let z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,z++)if(id>>z&1)a[i]|=1<<j;else a[j]|=1<<i;
 for(let i=0;i<n;i++)p[1<<i][i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(p[s][i]){H[s]+=p[s][i];let b=a[i]&~s;while(b){let u=b&-b;b-=u;p[s|u][31-Math.clz32(u)]+=p[s][i];}}
 let q=0;for(let s=1;s<N-1;s+=2)q+=H[s]*H[(N-1)^s];return [H[N-1],(2*(H[N-1]+q))%32];
}
function canon(n){
 const ps=[];function perm(a,b){if(!b.length){ps.push(a);return;}for(let i=0;i<b.length;i++)perm([...a,b[i]],b.filter((_,j)=>i!==j));}perm([],Array.from({length:n},(_,i)=>i));
 const I=Array.from({length:n},()=>Array(n).fill(0));let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)I[i][j]=I[j][i]=t++;
 const seen=new Uint8Array(1<<t),out=[];
 for(let u=0;u<seen.length;u++)if(!seen[u]){out.push(u);for(const p of ps){let w=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const a=p[i],b=p[j];if((u>>I[a][b]&1)^(a>b?1:0))w|=1<<I[i][j];}seen[w]=1;}}
 return out;
}
function expand6(u,e){let s=0,p=0,r=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++,s++){if(j===6){if(e>>r++&1)p|=1<<s;}else if(u&1<<((i*(11-i))/2+j-i-1))p|=1<<s;}return p;}
function profile(n,mask){const U=1<<n,E=Array(n).fill(0);let i=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++,i++){if(Math.floor(mask/2**i)%2)E[a]|=1<<b;else E[b]|=1<<a;}
let pt=new Int32Array(U*n),H=new Int32Array(U);
for(let S=1;S<U;S++)for(let a=0;a<n;a++)if(S>>a&1){const T=S^(1<<a);let v=0;if(!T)v=1;else for(let b=0;b<n;b++)if(T>>b&1&&E[b]>>a&1)v+=pt[T*n+b];pt[S*n+a]=v;H[S]+=v;}
let dp=[null,H];for(let k=2;k<=3;k++){const L=new Int32Array(U),prev=dp[k-1];for(let S=1;S<U;S++){const low=S&-S;for(let T=S;T;T=(T-1)&S)if(T&low)L[S]+=H[T]*prev[S^T];}dp.push(L);}
return dp.slice(1).map(x=>x[U-1]);}


function expand(n,u,e){let s=0,p=0,t=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,s++){if(j===n-1){if(e>>t++&1)p+=2**s;}else if(Math.floor(u/2**k++)%2)p+=2**s;}return p;}
function sig(n,u){const [h,p,q]=profile(n,u);return [h&63,(2*(h+p))&63,(((n%2?q+p:q-p+h)&15)>>3)];}
function pairs(rows){const S=[...new Map(rows.map(([h,p,b,w])=>[[h,p,b].join(),[h,p,b,w]])).values()];const M=new Map();for(const [h,p,b,x] of S)for(const [a,c,d,y] of S){const k=[(h-a)&63,(p-c)&63,b^d].join();if(!M.has(k))M.set(k,[x,y]);}return {S,M};}
function small(n){return n<=6?canon(n):canon(n-1).flatMap(u=>Array.from({length:1<<(n-1)},(_,e)=>expand(n,u,e)));}
function random(n,N){let x=27713;const rr=()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return x>>>0;};return Array.from({length:N},()=> (rr()*2**16+(rr()&65535))%2**(n*(n-1)/2));}

const packed=[[8,[170216743,55073481,4064271,1923971,100615627,109471985,160046028,84114960,20814625,232490547,130609382,165747997,110420440,172133938,98165808,77599654,136083673,47373577,247411899,152590829,266540456,167350948,77999286,98255187,237250227,21093686,146347137,177910035,209012784,260970890,10113309,245599919,98547959,5180407,181364240,78862579,108840621,238470446]],[9,[4733619495,46762842825,24163255311,60668337027,33118176715,63997110513,52773395404,33906982416,62029404961,22971177401,43719034419,22679187686,18956229917,44133835224,41511194162,37142258736,42221966246,39059224793,11261282683,59640044809,65477227707,39612602861,44289955240,23252800164,24774061238,50832556371,49360938675,22587660947,28743687478,29053431496,12069739774,26721457281,1520087315,22220720176,38378805642,42799120634,58260607261,57422352047,43316656375,58405821832,13564550259,20184079435,1340005523,53958670987,41952985834,25283982224,65005413777,31051441680,67441193797,25542934071,30680504563,26813580590,29285241778,36843616944,13378199712,22302577537,10501535318,28514625728,9156766780]],[10,[31340815011111,8407939417103,13186088393603,22535266003185,33794036472780,15976825585168,28992929110817,13698147047865,7327983568435,16652792557798,12663339949341,17911197786584,1278461775410,30136273069104,13823639937470,31650018523353,28186246744443,10642439462153,5631754843323,25745374254504,11181916169907,5520145799827,21194342522166,18239714766536,18978645318910,5114884632924,551275901203,1121732347952,3817950026122,26445701418671,32066592815351,13988445228023,27856672060304,6662075180433,29580426438160,20497953747974]]];
const want=[1,1,3,5,35,162,1024,512,1024,512];
for(let n=1;n<=10;n++){
 const A=n<=7?small(n):packed.find(([j])=>j===n)[1], z=pairs(A.map(u=>[...sig(n,u),u]));
 if(z.M.size!==want[n-1])throw Error("difference count "+n);
 if(n>=7){
  for(let h=0;h<64;h+=2)for(let b=0;b<64;b+=(n%2?4:8))for(let e=0;e<2;e++)
   if(!z.M.has([h,b,e].join()))throw Error("missing coordinate");
 }
 if(n===6){
  const G=[[0,0,0]], S=new Set(["0,0,0"]),D=[...z.M.keys()].map(v=>v.split(",").map(Number));
  for(const [a,b,c] of G)for(const [x,y,z] of D){
   const p=[(a+x)&63,(b+y)&63,c^z],k=p.join();if(!S.has(k)){S.add(k);G.push(p);}
  }
  if(G.length!==256)throw Error("generated group");
 }
}
```

The [folded divisor box archive](https://github.com/eliottcassidy2000/math/commit/25190cae19802e2ef93de72f4e302bc871b399a5) is a model for distinguishing a generated group from individually attainable values. The [canonical transfer-matrix archive](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) motivates retaining the external observer interface. The [eight-plane saturation ledger](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/hodge-eight-plane-walsh-lattice-and-saturation-bound.md) illustrates why matching a generated size is a separate proof obligation from computing the lattice. This result concerns tournament substitution, not Rule 30 time or Chan–Pak.
