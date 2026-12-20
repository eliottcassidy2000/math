# Seven cap-exception flags extend the growing Gilbreath certificate

Combine [the growing parity certificate](https://github.com/eliottcassidy2000/math/blob/8dcf1b04ed838b34a226f736eba077c0ff91b740/research/gilbreath-fixed-parity-growing-staircase-robust-heights.md) with [marked exception caps](https://github.com/eliottcassidy2000/math/blob/fc34c7071b651eb7bee28990ec5f92998880ee8d/research/euler-gilbreath-staircase-one-unbounded-cap-pulse.md). A constant cap 32 certifies 8,510 steps mathematically, but does not include the actual gaps. Raising the cap to 64 at exactly **seven marked positions** retains all 8,510 certifications AND includes the true prime sequence through **201,517**. All future heights consistent with those parities and caps are allowed independently. The seven bits here are seven marked positions (not the claim that encoding their addresses costs only seven bits).

An alternate menu compresses every gap to its parity and its upper cap rounded up to a multiple of 16. It certifies **8,538** appends through **201,823**, including actual gaps of maximum 43, and places raised caps at 326 positions. Multiples of 24 give 8,477 appends through 201,107 with 49 raised caps. Thus seven marked exceptions buy most of the improvement without reading their exact heights. No claim of optimal measurement cost is made.

Proof: the growing-box induction allows each new feed to have its own parity-constrained interval; certified binary end values still enter the next edge. Test the first-failing depth and verify that all true gaps lie inside their input boxes. An upper cap is a bound, not a stipulation that the actual value is at its cap. The added finite robustness says nothing about infinite renewal or the conjecture beyond the tested window.

```js
function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}



function growingParityBox(A,par,cap){
 const N=A.length+par.length,lo=new Uint32Array(N),hi=new Uint32Array(N),W=new Uint32Array((N+31)>>5);lo.set(A);hi.set(A);
 let hot=-1, visits=0;const msk=k=>k===32?-1:(1<<k)-1;
 for(let i=0;i<A.length;i++){if(A[i]&1)W[i>>>5]|=1<<(i&31);if(A[i]>1)hot=i;}
 const pre=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
 for(let t=0;t<par.length;t++){
  const L=A.length+t,want=par[t],H=typeof cap==="function"?cap(t):cap;let a=want?1:2,b=H-((H^want)&1);
  if(b<a||H>0xffffffff)throw Error("no legal feeds");
  let j=0,next=-1;
  for(;j<L&&(j<=hot||b>1);j++){
   const p=j>>>5,o=j&31,bit=(W[p]>>>o)&1,c=j<=hot?lo[j]:bit,d=j<=hot?hi[j]:bit,r=(a^c)&1;
   lo[j]=a;hi[j]=b;if(b>1)next=j;
   W[p]=(W[p]&~(1<<o))|((a&1)<<o);
   let m=Math.max(0,c-b,a-d),M=Math.max(b-c,d-a);
   a=m+((m^r)&1);b=M;visits++;
  }
  if(j===L&&b>1)return {h:t,fail:b,visits};
  for(;j<L;){
   const o=j&31,k=Math.min(32-o,L-j),p=j>>>5,mask=msk(k),
         x=(W[p]>>>o)&mask,v=pre(x),out=((v<<1)^(-a))&mask;
   W[p]=(W[p]&~(mask<<o))|(out<<o);a^=(v>>>(k-1))&1;b=a;j+=k;
  }
  W[L>>>5]=(W[L>>>5]&~(1<<(L&31)))|((a&1)<<(L&31));
  hot=next;
 }
 return {h:par.length,visits};
}

const [p,A]=diagonal(100000),P=primes(210000),i=P.indexOf(p);
const G=P.slice(i+1,i+8550).map((q,j)=>(q-P[i+j])/2);
const flags=[2951,4766,5271,6192,6336,7288,7415],F=new Set(flags.map(t=>t-1));
const check=(cap,n,end,num)=>{
 const R=growingParityBox(A,G.map(x=>x&1),cap);
 if(p!==99991||R.h!==n||P[i+n]!==end||
    G.slice(0,n).some((g,t)=>g>cap(t))||
    G.slice(0,n).filter((g,t)=>cap(t)>cap(-1)).length!==num)throw Error([R,n,end,num]);
};
check(t=>F.has(t)?64:32,8510,201517,7);
for(const [b,n,end,num] of [[16,8538,201823,326],[24,8477,201107,49]]){
 check(t=>t<0?b:b*Math.ceil(G[t]/b),n,end,num);
}
```
