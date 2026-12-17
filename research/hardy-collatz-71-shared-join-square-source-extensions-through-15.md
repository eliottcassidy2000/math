# The named 71-step double-chord joins cannot be extended to square rivals within 15 moves

Keep the two [sharp shared-join cylinders](https://github.com/eliottcassidy2000/math/blob/4061f001fdf255b38b2eb9caf02b41e5b582ca74/research/ramanujan-collatz-first-double-square-shared-fresh-joins-at-71.md) and the [integral 5/13 ray inside the depth-64 corridor](https://github.com/eliottcassidy2000/math/blob/881cf35401ac01c727a56b66ac2c2b1c644f88c5/research/collatz-depth64-all-9365-pin12-words-and-sharp-71-double-square-joins.md). The two landing-5 words have length 71 and the two landing-13 words have lengths 65 and 70. Treat each word as a fixed prefix and allow **0–15 further inverse moves**. None gives a smaller integer square rival on this ray in the corridor. This does not exclude other reverse words, other rays, or square rivals at other landings.

The resumed ternary word is legal only on the same marked start progression. Retain that progression as an affine cylinder and refine it at an odd inverse, instead of restarting the search without the old word. The seed lies in x=23547 mod 65536 on this corridor. On the first cylinder, the first smaller extensions passing the dyadic square test are `EO` at landing 5 and `EEOEO^8EO` at landing 13 (the replay uses literal bits). On the second they are `EO` and `OEO`. The four first dyadic candidates have stationary odd-prime vetoes respectively **3 mod 19, 7 mod 11, 8 mod 13, 7 mod 17**; the last uses a two-state orbit with a constant endpoint residue. Thus adding two or three inverse edges is not enough even though the original terminal odd block no longer gives the basic mod-8 veto. The main scan below only needs stationary *one-state* seed residues.

Among the specified 21 stationary primes at most 199, exactly five minimum banks of **nine primes** hit every candidate surviving the dyadic test and inverse/height conditions through +15. One bank is {7,37,41,47,59,79,113,149,199}. The minimum is relative to this screen and this prime list, not an information bound on all possible arithmetic tests. Some candidates outside the final bank may be globally impossible for unrelated reasons.

## Exact replay

Write (a x+b)/q for each forward or reverse affine prefix. Integrality at the next letter is a single progression refinement. For a unit direction at 2 the incumbent denominator q is odd at these late endpoints; when the valuation and odd part are stable on the dyadic class, reject precisely the nonsquares there. Ambiguous dyadic classes are retained. For an odd prime in the fixed bank the marked representative times U^203925 gives x mod p from the landing-13 root, and U^(H/8192)=(1,0) there, so the computed seed residue applies to every exponent used for the corridor and both ternary cylinders. The stricter all-prime screen is not needed for the result.

```js
const tab=[["693064755647","00000010010110010100010111101111111110011001101111111011110101111111111","00001000111101001001101111010000111110101010111111111111101111111"],["7208444259323","00000010010110010100010111101111111110011001101111111011111101101111111","0000100011110100100110111101000011111010101011111111111110111110101111"]];
const entries=[[7,3],[11,8],[13,11],[19,6],[29,25],[37,14],[41,38],[43,19],[47,11],[53,11],[59,9],[71,42],[73,28],[79,32],[89,39],[97,0],[109,74],[113,8],[139,49],[149,71],[199,190]];
const mod=(a,m)=>(a%m+m)%m,D=125995n,H=15290200741155840000000n;
const P=[18008697289626458961461397250n,50734763773610780517650785n];
function unit(){const s=354n;let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;
 for(;;){const a=(P+s)/Q;[h,H]=[a*h+H,h];[k,K]=[a*k+K,k];
  if(h*h-D*k*k===1n)return [h,k];P=a*Q-P;Q=(D-P*P)/Q;}}
function mul([a,b],[c,d],p){return [mod(a*c+D*b*d,p),mod(a*d+b*c,p)];}
function pow(x,k,p){let a=[1n,0n];for(;k;k>>=1n,x=mul(x,x,p))if(k&1n)a=mul(a,x,p);return a;}
const zp=(x,e,p)=>pow([x,0n],e,p)[0],U=unit();
const bank=entries.map(([p,x])=>{p=BigInt(p);x=BigInt(x);
 if(pow(U,H/8192n,p).join()!=="1,0")throw Error("stationarity");
 const [,Y]=mul(P,pow(U,203925n,p),p), beta=Y*zp(80n,p-2n,p)%p;
 if(mod((8192n*beta*beta-44143n)*zp(27875n,p-2n,p),p)!==x)throw Error("seed");
 const Q=new Set;for(let j=0n;j<p;j++)Q.add(j*j%p);
 return [p,x,Q];
});
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function simp(a,b,q){const g=gcd(gcd(a,b),q);return [a/g,b/g,q/g];}
function child(a,b,q,c){return c==="0"?simp(2n*a,2n*b,q):simp(2n*a,2n*b-q,3n*q);}
function square2(a,b,q){let z=a*23547n+b,M=a*65536n,h=0;if(q%2n===0n)throw Error("odd denominator");
 while(z%2n===0n&&M%8n===0n){if(M===4n)return true;z/=2n;M/=2n;h++;}
 return M%8n!==0n||h%2===0&&mod(z*q,8n)===1n;}
const x0=1019n+512n*3n**14n*12n,S=8192n*3n**14n,m0=S*3n**28n, Bs=new Set;
for(const [r,w5,w13] of tab)for(const [j,w] of [[5,w5],[13,w13]]){
 let y=[1n,0n,1n];for(const c of "1101101101011".slice(0,j))
   y=c==="0"?simp(y[0],y[1],2n*y[2]):simp(3n*y[0],3n*y[1]+y[2],2n*y[2]);
 for(const c of w)y=child(...y,c);
 let rows=[[y,x0+S*BigInt(r),m0,""]];
 for(let d=0;d<=15;d++){
  for(const [[a,b,q],r,M,word] of rows){
   if(a>=q&&a*r+b<q*r)throw Error("small exceptional intercept");
   if(a>=q||!square2(a,b,q))continue;
   let m=0;bank.forEach(([p,x,Q],i)=>{if(!Q.has(mod((a*x+b)*zp(q%p,p-2n,p),p)))m|=1<<i;});
   if(!m)throw Error("uncovered "+word);Bs.add(m);
  }
  if(d===15)break;
  rows=rows.flatMap(([A,r,M,w])=>["0","1"].flatMap(c=>{
   const K=child(...A,c),[a,b,q]=K,L=q/gcd(q,a*M);if(L>3n)throw Error("refinement");
   let out=[];for(let t=0n;t<L;t++)if((a*(r+M*t)+b)%q===0n)out.push([K,r+M*t,M*L,w+c]);
   return out;}));
 }
}
function pop(n){let k=0;for(;n;n&=n-1)k++;return k;}
const C=[...Bs].sort((a,b)=>pop(a)-pop(b)).filter((m,i,A)=>!A.slice(0,i).some(v=>(v&m)===v));
let opt=22,sol=new Set();
function solve(m,k){if(k>opt)return;const q=C.find(c=>!(c&m));if(q===undefined){
 if(k<opt){opt=k;sol=new Set;}sol.add(m);return;}
 for(let j=0;j<bank.length;j++)if(q>>j&1)solve(m|1<<j,k+1);}
solve(0,0);
if(Bs.size!==4256||C.length!==856||opt!==9||sol.size!==5)throw Error("bank");
```
