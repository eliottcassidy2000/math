# Neither sharp length-54 square-source tape can carry a step-13 square chord

[Gauss exhibited two length-54 tapes and four marked rays](https://github.com/eliottcassidy2000/math/blob/c1102159e720036accb9667e9557462f473747b5/research/collatz-first-thirteen-sharp-length-54-square-source-witnesses.md). Lagrange [rejected the named pin-12 ray](https://github.com/eliottcassidy2000/math/blob/42be535657244c8eb2fe5b7e11b789392fcefef3/research/collatz-length54-pin12-no-landing13-chord-mod13.md). The following stronger exclusion covers **all integral orbits** of both named tapes, not just the four witnesses, and does not require the fine dyadic mark or the missed ternary seed class.

Let q be the root of the step-five chord and r the square root of the smaller source. Gauss's equations are X²−DY²=N with X=2^27 q; D=339, N=98042945235611725, Y=3^15 r for the first word; D=113, N=330558242093879527, Y=3^16 r for the second. For the branch-12 prefix the step-13 chord is (27875 q²+81837)/28928. To rule out a square it is enough to know this value mod 13. We retain only the necessary mark 27|Y, cheaper than either stipulated division.

Factor positive N, enumerate square common divisors d²|N, and put n=N/d². In a primitive solution Y/d is a unit mod n; every solution gives a square root z of D mod n. The approximation (X/d−zY/d)/(nY/d) to (sqrt(D)−z)/n is a convergent: its error is 1/((Y/d)(X/d+sqrt(D)Y/d)), below 1/(2(Y/d)²). The sign-aware complete-quotient recurrence of [the two-chord census](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md) lists a representative for each orbit with **positive** norm. Quotients between primitive solutions in the same root class are integral norm-one units, so a single representative suffices. Sign changes do not alter q² and replacing the exponent by its negative is included in the finite residue cycles. Sweep each orbit modulo 27·13.

| Word | All integral root-class orbits | Orbits meeting 27 divides Y | Allowed step-13 chord residues mod 13 |
|---|---:|---:|---|
| sqrt(339) tape | 12 | 2 | 6 |
| sqrt(113) tape | 24 | 8 | 5, 6 |

Both residues are nonsquares. If only 9|Y is imposed this particular screen leaves square residues (4 for the first word, 1 for the second), so it is important to keep the shared exponent through at least the third ternary digit. The counts are root-class orbits in the indicated order Z[sqrt(D)], not a count in the maximal order. This does not rule out a different length-54 word, a longer square-source witness, or the two known joint chord families without these source tapes.

```js
const mod=(x,m)=>(x%m+m)%m;
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function factor(n){let out=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){let e=0;while(n%p===0n){n/=p;e++;}out.push([p,e]);}if(n>1n)out.push([n,1]);return out;}
function crt(x,m,y,p){let j=0n;while(mod(x+m*j,p)!==y)j++;return x+m*j;}
function roots(D,N){let roots=[0n],M=1n;for(const [p,e] of factor(N)){const l=[];const q=p**BigInt(e);for(let z=0n;z<q;z++)if(mod(z*z-D,q)===0n)l.push(z);roots=roots.flatMap(x=>l.map(y=>crt(x,M,y,q)));M*=q;}return roots;}
function cf(D,N,z){
 const S=BigInt(Math.floor(Math.sqrt(Number(D))));if(S*S>=D||(S+1n)**2n<=D)throw Error("sqrt");
 let P=-z,Q=N,h=1n,k=0n,H=0n,K=1n,i=0,seen=new Map,hits=[],small=N;
 for(;;){let key=[P,Q,i%2].join();if(seen.has(key))return {z,pre:seen.get(key),period:i-seen.get(key),hits,small};
 seen.set(key,i);
 let q=floor(P+S+(Q<0n?1n:0n),Q);
 [h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
 P=q*Q-P;Q=(D-P*P)/Q;
 const x=N*h+z*k,y=k,norm=x*x-D*y*y;
 if(norm!==(i%2?1n:-1n)*N*Q)throw Error("identity");
 if(norm===N)hits.push([i,x,y]);
 const size=Q<0n?-Q:Q;if(size<small)small=size;
 i++;
 if(i>10000)throw Error("cycle");
 }}
function analyze([name,a,b,c]){
 const K=factor(a*b).reduce((s,[p,e])=>s*p**BigInt(Math.floor(e/2)),1n),D=a*b/K**2n,N=-a*c;
 let ds=[1n];for(const [p,e] of factor(N))ds=ds.flatMap(d=>Array.from({length:1+Math.floor(e/2)},(_,k)=>d*p**BigInt(k)));
 const tab=ds.map(d=>({d,states:roots(D,N/(d*d)).map(z=>cf(D,N/(d*d),z))}));
 return {name,a,b,c,K,D,N,tab,Xzero:N%D===0n};
}

const gcd=(a,b)=>{for(;b;)[a,b]=[b,a%b];return a<0n?-a:a;};
function unit(D){const S=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;for(let i=0;i<10000;i++){let q=(P+S)/Q;
[h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
if(h*h-D*k*k===1n)return [h,k];
P=q*Q-P;Q=(D-P*P)/Q;}throw Error("unit");}
function mul([a,b],[c,e],D,m){return [mod(a*c+D*b*e,m),mod(a*e+b*c,m)];}
function pow(u,k,D,m){let a=[1n,0n];for(;k;k>>=1n,u=mul(u,u,D,m))if(k&1n)a=mul(a,u,D,m);return a;}


function prime64(n){if(n<2n)return false;let d=n-1n,k=0;while(!(d&1n)){d>>=1n;k++;}
 return [2n,325n,9375n,28178n,450775n,9780504n,1795265022n].every(a=>{if(a%n===0n)return true;let x=power(a,d,n);if(x===1n||x===n-1n)return true;for(let i=1;i<k;i++){x=x*x%n;if(x===n-1n)return true;}return false;});
}
function power(a,e,n){let r=1n;for(a=mod(a,n);e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r;}
function sqrt(a,p) {a=mod(a,p);if(a===0n)return 0n;if(power(a,(p-1n)/2n,p)!==1n)return null;if(p%4n===3n)return power(a,(p+1n)/4n,p);let q=p-1n,s=0;while(!(q&1n)){q>>=1n;s++;}let z=2n;while(power(z,(p-1n)/2n,p)!==p-1n)z++;let c=power(z,q,p),r=power(a,(q+1n)/2n,p),t=power(a,q,p),m=s;while(t!==1n){let i=0,x=t;while(x!==1n){x=x*x%p;i++;}let b=power(c,1n<<BigInt(m-i-1),p);r=r*b%p;t=t*b*b%p;c=b*b%p;m=i;}return r;}
function rootBy(D,fs) {let R=[0n],M=1n;for(const [p,e] of fs){if(!prime64(p))throw Error('prime'); const g=sqrt(D,p); if(g===null)return [];let local=[...new Set([g,mod(-g,p)])],Q=p;for(let i=1;i<e;i++){let tmp=[];for(const x of local)for(let j=0n;j<p;j++)if((x+Q*j)**2n%(Q*p)===D%(Q*p))tmp.push(x+Q*j);local=tmp;Q*=p;}
const inv=power(M,Q/p*(p-1n)-1n,Q);R=R.flatMap(r=>local.map(l=>r+M*mod((l-r)*inv,Q)));M*=Q;}return R;}
const norms=[[339n,98042945235611725n,[[5n,2],[2617n,1],[1498554760957n,1]]],[113n,330558242093879527n,[[7n,1],[13n,2],[283n,1],[987362912443n,1]]]];
function profiles(){return norms.map(([D,N,fs])=>{
 if(fs.reduce((a,[p,e])=>a*p**BigInt(e),1n)!==N)throw Error('factor');
 const ds=fs.flatMap(([p,e])=>e===2?[1n,p]:[]);
 return [D,N,unit(D),ds.map(d=>[d,rootBy(D,fs.map(([p,e])=>[p,d===p?e-2:e]).filter(x=>x[1]>0)).map(z=>cf(D,N/(d*d),z)).map(r=>[r.z,r.period,r.hits.filter(([,x,y])=>gcd(x,y)===1n).slice(0,1).map(([,x,y])=>[d*x,d*y])])])];
});}


function projection(D,U,b,k){
 const p=3n**BigInt(k),m=13n*p;let r=b,found=[],t=0;
 do {
  if(r[1]%p===0n){
   const q2=mod((r[0]*power(2n,9n,13n))**2n,13n);
   found.push(Number(mod((27875n*q2+81837n)*power(28928n,11n,13n),13n)));
  }
  r=mul(r,U,D,m);
  if(++t>10_000)throw Error('cycle');
 }while(r.join()!==b.map(x=>mod(x,m)).join());
 return found;
}
const rowsOut=profiles().map(([D,N,U,parts])=>{
 const reps=parts.flatMap(([d,tab])=>tab.flatMap(r=>r[2]));
 return [reps.length,...[2,3].map(k=>{
  const lists=reps.map(b=>projection(D,U,b.map(x=>mod(x,13n*3n**BigInt(k))),k)).filter(a=>a.length);
  return [lists.length,[...new Set(lists.flat())].sort((a,b)=>a-b)];
 })];
});
if(JSON.stringify(rowsOut)!==JSON.stringify([[12,[4,[4,6,8]],[2,[6]]],[24,[8,[1,5,6,8]],[8,[5,6]]]]))throw Error(JSON.stringify(rowsOut));

```
