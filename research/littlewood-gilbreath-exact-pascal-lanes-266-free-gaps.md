# Exact coupled Pascal lanes certify 266 free terminal half-gaps

Freeze the actual consecutive odd-prime half-gap tape from 3 through **80,420,113**. Append any **266** positive integer half-gaps, all at most 8,192. By depth **4,683,702** the entire surviving normalized row is binary, independently of all appended magnitudes and parities. This strengthens the [264-gap certificate](https://github.com/eliottcassidy2000/math/blob/14e0e0e9632c9784d88c3fcb1a8e4d7322d3b171/research/shannon-gilbreath-264-terminal-gaps-polynomial-lane-certificate.md), which minimizes each dyadic lane separately. The exact coupled calculation reaches depth 4,647,420 at the 264th site, then 4,665,633 and 4,683,702. At site 267 the exact uniform sequential charge schedule can guarantee only 3,761 more ones before the old apex, short of 8,191; this is not an obstruction to the underlying nonlinear statement.

The normalized apex of the 266-gap extension is **1 XOR the parities of gaps 10, 218, 234, 250 and 266**, with positions one-based among appends. The other 261 parities need not be read. The [original prime-2 left-wall transfer](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md) also extends to 266: the old verified wall and the new binary cone overlap, and its recursion `|2H−1|` is 1 for either binary H. No parity reads are needed for that original wall. Fixed finite ancestry and synthetic appends only; this does not give the infinite conjecture.

## Exact weighted minimum over all shared append parities

At the predecessor of site j (0-based), the XOR change to the all-even baseline is the first j columns of the Pascal-mod-2 matrix, read on time lanes of period R, the least power of two at least j. Let `c_i(0),c_i(1)` be the resulting numbers of ones contributed by lane i for its two possible flips. The key is to minimize the cost **subject to all lane flips coming from the same j bits**, rather than letting each lane choose its own flip.

Split the R rows into two equal halves. The Lucas matrix has block shape
```
[P  0]
[P  P]
```
where P is the smaller full Pascal matrix and is invertible. If j≤R/2, the upper and lower flips are equal, so combine matched costs by addition. If j>R/2, the first half of the columns makes the upper flips entirely free, independent of the high columns. The lower flip differs from the upper one by the first j−R/2 columns of the smaller Pascal matrix. Thus for each paired lane the reduced costs for the difference bits 0 and 1 are
```
min(c_low(0)+c_high(0), c_low(1)+c_high(1))
min(c_low(0)+c_high(1), c_low(1)+c_high(0)).
```
Recurse on the smaller lanes. This calculates the exact minimum for one charge window in O(R) operations; each added time slot updates one path in O(log R). No enumeration of parity assignments. The recursion agreed with direct enumeration on 380 weighted toy boards. This is an exact count of worst-case available ones after the predecessor is binary, not a claim that all sequential worst cases are attained by one append vector.

Once the predecessor is permanently binary, each one lowers a nonbinary site by one and zeros do nothing. The global normalized magnitude cap is 8192 by nonnegative absolute-difference contraction. Thus each site becomes binary after 8191 guaranteed ones. Use the checked old binary collar from the earlier certificate and start depth 16.

## Exact replay

```js
const X=80420113,N=4692519,K=267,B=8192,z=new Uint8Array((X>>1)+1);
z[0]=1;
for(let p=3;p*p<=X;p+=2)if(!z[p>>1])for(let q=p*p;q<=X;q+=2*p)z[q>>1]=1;
const E=new Uint8Array(N);let at=N,last=3,max=0;
for(let p=5;p<=X;p+=2)if(!z[p>>1]){
 const gap=(p-last)/2;max=Math.max(max,gap);E[--at]=gap&1;last=p;
}
if(at||last!==X||max!==110)throw Error("anchor");
const d=N+265;
let base=0;for(let s=d;;s=(s-1)&d){if(s<N)base^=E[N-1-s];if(s===0)break;}
const active=Array.from({length:266},(_,i)=>i+1).filter(i=>((N+i-1)&d)===N+i-1);
if(base!==1||active.join()!=="10,218,234,250,266")throw Error("apex read");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)
 for(let j=i+h;j<Math.min(i+2*h,N);j++)E[j]^=E[j-h];
let W=0n,t=0;const keep=(1n<<BigInt(K))-1n,steps=[];
function advance(){W=(W^(W<<1n)^BigInt(E[t]))&keep;t++;}
while(t<16)advance();
let stopped=null;
for(let j=0;j<K;j++){
 let R=1<<Math.ceil(Math.log2(Math.max(1,j))), f=j, n=R, levels=[];
 while(n>1){
   levels.push({a:new Int32Array(n),b:new Int32Array(n),m:n>>1,free:f>(n>>1)});
   if(f>(n>>1))f-=n>>1;n>>=1;
 }
 levels.push({a:new Int32Array(1),b:new Int32Array(1)});
 let out=0,T=t,mask=j?1n<<BigInt(j-1):0n;
 while(out<B-1&&t<N){
   if(j===0)out+=E[t];
   else {
     let lane=t&(R-1),L=levels[0];(W&mask?L.a:L.b)[lane]++;
     for(let k=0;k+1<levels.length;k++){
       let {a,b,m,free}=levels[k], i=lane&(m-1), q=i+m,U=levels[k+1];
       if(free){U.a[i]=Math.min(a[i]+a[q],b[i]+b[q]);U.b[i]=Math.min(a[i]+b[q],b[i]+a[q]);}
       else {U.a[i]=a[i]+a[q];U.b[i]=b[i]+b[q];}
       lane=i;
     }
     let L0=levels.at(-1);out=f?Math.min(L0.a[0],L0.b[0]):L0.a[0];
   }
   advance();
 }
 if(out<B-1){stopped=[j+1,out,N-T];break;}
 steps.push(t);
}
if(steps.length!==266||steps[263]!==4647420||steps[264]!==4665633||
   steps[265]!==4683702||stopped.join()!=="267,3761,8817")throw Error("census");
```
