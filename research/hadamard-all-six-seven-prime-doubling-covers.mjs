// Exact finite certificate: unrestricted covers of doubling exponents with <=7 distinct odd primes.
const assert=(x,msg='assertion failed')=>{if(!x)throw Error(msg)};
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
function prime(p){if(p<2n)return false;for(let q=2n;q*q<=p;q++)if(p%q===0n)return false;return true}
function order(p){let x=2n,j=1;while(x!==1n){x=x*2n%p;j++}return j}
function factors(n){let x=(1n<<BigInt(n))-1n,F=[];for(let q=3n;q*q<=x;q+=2n){if(x%q===0n){F.push(q);while(x%q===0n)x/=q}}if(x>1n)F.push(x);return F}
const cs={};for(let n=2;n<=32;n++)cs[n]=factors(n).filter(p=>order(p)===n).map(String);
function checked(n,F){let Q=(1n<<BigInt(n))-1n;for(let p of F.map(BigInt)){assert(prime(p));assert(Q%p===0n);while(Q%p===0n)Q/=p}assert(Q===1n);return F.map(BigInt).filter(p=>order(p)===n).map(String)}
cs[36]=checked(36,[3,5,7,13,19,37,73,109]);
cs[48]=checked(48,[3,5,7,13,17,97,241,257,673]);
cs[64]=checked(64,[3,5,17,257,641,65537,6700417]);
// Free residue count by compatible CRT intersections. Every calculation is an exact integer.
function free(D,R,L){
 assert(Number.isSafeInteger(L)&&L<2**45);
 let f=L; for(let mask=1;mask<1<<D.length;mask++){
   let ell=1,s=0,ok=true;
   for(let i=0;i<D.length&&ok;i++)if(mask>>i&1){
     s++;ell=lcm(ell,D[i]);for(let j=0;j<i;j++)if((mask>>j&1)&&((R[i]-R[j])%gcd(D[i],D[j]))){ok=false;break}
   }
   if(ok){assert(L%ell===0);f+=(s%2?-1:1)*L/ell}
 }assert(Number.isSafeInteger(f)&&f>=0);return f;
}
function census(cap){
 let nodes=0,hi=0,found=[],hist=Array(cap+1).fill(0);
 function go(D,R,L){
   nodes++;hist[D.length]++;let u=free(D,R,L);
   if(!u){found.push([D,R,L]);return}
   let rem=cap-D.length;if(!rem)return;
   let H=Number(BigInt(rem)*BigInt(L)/BigInt(u));hi=Math.max(hi,H);
   for(let d=D.at(-1)||2;d<=H;d++){
     // Relax ALL unknown larger orders at search time, even allowing unlimited distinct guards.
     if(d<=32&&D.filter(x=>x===d).length>=cs[d].length)continue;
     for(let r=0;r<gcd(L,d);r++)go([...D,d],[...R,r],lcm(L,d));
   }
 }
 go([],[],1);
 let minimal=found.filter(([D,R,L])=>D.every((_,i)=>free(D.filter((_,j)=>j!==i),R.filter((_,j)=>j!==i),L)>0));
 return {nodes,hi,hist,found,minimal};
}
function pow(a,n,p){let v=1n;while(n){if(n&1n)v=v*a%p;a=a*a%p;n>>=1n}return v}
function crt(P,R,D){let x=0n,M=1n;for(let i=0;i<P.length;i++){let p=BigInt(P[i]),y=(p-pow(2n,BigInt((D[i]-R[i])%D[i]),p))%p;let z=(y-x%p+p)%p*pow(M%p,p-2n,p)%p;x+=z*M;M*=p}if(x===0n)x=M;if(x%2n===0n)x+=M;return [x,M]}
const a=census(6), b=census(7);
assert(a.nodes===2184&&a.hi===32&&a.minimal.length===2);
assert(b.nodes===59274&&b.hi===64&&b.minimal.length===43);
const seen=new Set(),out=[];
for(let [D,R,L] of b.minimal){
 assert(D.every(d=>cs[d]),'unfactored surviving order');
 function assign(P){
  if(P.length===D.length){
    for(let t=0;t<L;t++){
      let Q=R.map((r,i)=>(r+t)%D[i]);
      let key=P.map((p,i)=>[Number(p),Q[i]]).sort((a,b)=>a[0]-b[0]).map(x=>x.join(':')).join(',');
      if(seen.has(key))continue;seen.add(key);
      // literal coverage and indispensability, not just inclusion-exclusion
      assert(Array.from({length:L},(_,n)=>D.filter((d,i)=>n%d===Q[i]).length).every(x=>x>0));
      assert(D.every((d,i)=>Array.from({length:L},(_,n)=>n).some(n=>n%d===Q[i]&&D.every((e,j)=>i===j||n%e!==Q[j]))));
      let [x,M]=crt(P,Q,D);let y=2n*M-x;
      assert(P.every((p,i)=>(x*pow(2n,BigInt(Q[i]),BigInt(p))+1n)%BigInt(p)===0n));
      out.push({x,y,M,P,Q,D});
    }return;
  }
  for(let p of cs[D[P.length]])if(!P.includes(p))assign([...P,p])
 }
 assign([])
}
assert(out.length===2128&&out.filter(x=>x.P.length===6).length===48);
const min=(xs,k)=>xs.reduce((a,b)=>a[k]<b[k]?a:b);
assert(min(out,'x').x===78557n&&min(out,'y').y===509203n);
assert(min(out.filter(x=>x.P.length===6),'x').x===271129n);
let counts={};for(let x of out)counts[x.D.join(',')]=(counts[x.D.join(',')]||0)+1;
console.log(a.hist,b.hist,counts);
console.log('Minimum positive odd plus and minus coefficients',min(out,'x'),min(out,'y'));
