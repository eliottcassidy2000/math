# An unsigned trace reads the next five-adic digit at 8,191

On the four positively oriented [marked 29-inverse Pell rays](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md), at either cooling length, the positive chord root has **c=20 mod 25**. The next observable digit c/5 mod 25 takes values 4, 9, 19. [Ramanujan's full-point period comparison](https://github.com/eliottcassidy2000/math/blob/12814ba81209aae40648a0b569d79d4db3c6051a/research/ramanujan-collatz-29-word-five-phase-visibility-two-primes.md) identifies the shared factor 5 at 8,191. **The seed residue alone, without a signed Pell coordinate, cooling label, or ray label, determines this three-way digit.** Across all the rays and cooling classes, its three fibers have 78,78,39 residues. The raw seed at 65,537 is compatible with all three values, even on a fixed ray and cooling class.

For a short arithmetic read, write K=20945872230, N=4837154307850, X=32768c and D_chord=K/6. Recover X² mod 8,191 from the seed n via u=(n+1)/2^20 and c²=(D_chord·u−5)/4. Put t=4X²/N−2, and evaluate C_39(t), with C_0=2, C_1=t and C_(j+1)=t C_j−C_(j−1). The sets {1427,2020}, {3230,8117}, {1588} encode 4,9,19, respectively. In the norm algebra this is the trace of ((X+√K Y)²/N)^39, a power that retains the five-phase component. The two shifts 1050 and 4795 are the only shifted quadratic characters constant on every digit class; they both give −1 throughout. This rules out a bank made of class-constant shifted bits, not a joint decoder from nonconstant bits.

The [attaining square pair](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md) fixes exponents modulo 24,576 for divisibilities and modulo 49,152 for cooling. On a fixed cooling class the Pell-state periods modulo 8,191, 65,537 and 125 are 195, 4 and 25; the normalized c/5 mod 25 projection has period 5. The replay visits full combined periods. It reconstructs both representatives from [the corrected earlier read](https://github.com/eliottcassidy2000/math/blob/900651295407af7ccaae600691ef85b5993e3151/research/collatz-cooling-characters-65537-and-8191-robust-joint-read.md). The positive norm and positive X make the sign convention valid on conjugate rays as well. This is an exact read on those rays, not a new square join or an observation on arbitrary local phases.

```js
const D=20945872230n,N=4837154307850n,p=65537n,Q=294912n;
const mod=(a,m=p)=>(a%m+m)%m;
function mul([a,b],[c,d],m){return [mod(a*c+D*b*d,m),mod(a*d+b*c,m)];}
function pow(x,k,m){let z=[1n,0n];for(;k;k>>=1n,x=mul(x,x,m))if(k&1n)z=mul(z,x,m);return z;}
const inv=(x,m)=>pow([x,0n],m-2n,m)[0];
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function rep(z,T){
 const m=N/25n;let P=z,Q=m,U=0n,u=1n,V=1n,v=0n;
 for(let i=0;i<=T;i++){
   const a=floor(P+144726n+(Q<0n?1n:0n),Q);
   [U,u]=[u,a*u+U];[V,v]=[v,a*v+V];
   P=a*Q-P;Q=(D-P*P)/Q;
 }
 const x=5n*(m*u-z*v),y=5n*v;
 if(x*x-D*y*y!==N)throw Error("norm");
 return [x,y];
}
const R=rep(126217991262n,1395),T=rep(67268181052n,9931);

function unit(m){
 const h=144726n;let a=h,P=0n,Q=1n,U=0n,u=1n,V=1n,v=0n,j=0;
 do{[U,u]=[u,mod(a*u+U,m)];[V,v]=[v,mod(a*v+V,m)];
    P=a*Q-P;Q=(D-P*P)/Q;a=(h+P)/Q;j++;
 }while(a!==2n*h);
 if(j!==11314)throw Error("continued fraction");
 return [u,v];
}
if(R[0]<=0n||T[0]<=0n)throw Error("orientation");
const G=unit(125n),H=pow(G,49152n,125n),maps={};
for(const [r,k] of [[R,494n],[T,24081n],[[R[0],-R[1]],24082n],[[T[0],-T[1]],495n]])
 for(const off of [0n,24576n])for(const [q,L] of [[8191n,975],[65537n,100]]){
   const e=k+off,A=unit(q),J=pow(A,49152n,q),qD=inv(D/6n,q),qX=inv(32768n,q);
   const M=maps[q]??=new Map;
   let w=mul(r,pow(A,e,q),q),v=mul(r,pow(G,e,125n),125n),S=new Map;
   const initial=w.join()+"/"+v.join();
   for(let h=0;h<L;h++){
    if(mod(v[0],25n)!==10n)throw Error("first digit");
    const digit=Number(mod(v[0]/5n*7n,25n)), c=mod(w[0]*qX,q);
    const n=Number(mod((1n<<20n)*(4n*c*c+5n)*qD-1n,q));
    for(const m of [S,M]){if(!m.has(n))m.set(n,new Set);m.get(n).add(digit);}
    if(q===8191n){
      const t=mod(4n*w[0]**2n*inv(N,q)-2n,q);let a=2n,b=t;
      for(let z=1;z<39;z++)[a,b]=[b,mod(t*b-a,q)];
      if(!({4:[1427n,2020n],9:[3230n,8117n],19:[1588n]}[digit]?.includes(b)))throw Error("trace");
    }
    w=mul(w,J,q);v=mul(v,H,125n);
   }
   if(w.join()+"/"+v.join()!==initial)throw Error("period");
   if(q===8191n?(S.size!==195||[...S.values()].some(a=>a.size!==1)):
      ([...S.values()].some(a=>a.size!==3)))throw Error("local fibers");
 }
const dict=maps[8191n],F=[4,9,19].map(d=>[...dict].filter(([,S])=>S.has(d)).map(([n])=>n));
if(dict.size!==195||F.map(a=>a.length).join()!=="78,78,39")throw Error("joint fibers");
const sq=new Set(Array.from({length:8190},(_,i)=>(i+1)**2%8191)),good=[];
for(let b=0;b<8191;b++){
 const out=F.map(A=>new Set(A.map(n=>{const x=(n+b)%8191;return x===0?0:sq.has(x)?1:-1;})));
 if(out.every(a=>a.size===1))good.push([b,out.map(a=>[...a][0])]);
}
if(JSON.stringify(good)!=="[[1050,[-1,-1,-1]],[4795,[-1,-1,-1]]]")throw Error("characters");
```
