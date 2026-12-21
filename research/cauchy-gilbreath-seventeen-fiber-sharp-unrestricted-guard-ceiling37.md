# The 17-way guard ceiling drops to 37 when phases can vary freely by tape

Keep the marked `4653` history, the same seventeen cap-six tapes and the same base wheel phases as in [the coordinate-grid construction](https://github.com/eliottcassidy2000/math/blob/aef92e7874f48882cc736b3ee70ec636443726c3/research/cauchy-gilbreath-cap6-seventeen-fiber-prime-grid-sharp-ceiling41.md). Allow the phase at each additional guard prime to be chosen independently for each tape. Then both sharp bounds can be attained at once:

- **Seven primes** are necessary and sufficient for one menu serving all seventeen branches.
- The least possible largest guard prime is **37**. The seven primes 13,17,19,23,29,31,37 suffice; five branches fail if only primes through 31 are supplied.

Why the size lower bound is global: the branch `4354362435` requires seven guards even with all primes through 89 offered. Two half-offsets in the complete block differ by at most 57, so a prime above 57 covers at most one hole. Any solution with at most six guards can replace its primes above 57 by six interchangeable distinct primes in (57,89] without disturbing retained sites. These are included in the test. Exact enumeration is a mask dynamic program: at a prime pick at most one residue class missing the retained sites, OR its covered-hole mask with the current mask, and minimize the number of primes used. Hence the result does not assume a greedy cover or a shared prime phase.

The same phase table gives one admissible **255-form** family: independently assemble each branch's root residues by CRT, fill unused primes through 255 with phases missing that branch's retained sites, and translate roots by different multiples of the common modulus to ensure separation. Under Dickson, all seventeen disjoint consecutive-prime blocks then occur at one parameter, but the roots are not asserted to be an additive grid in the four address coordinates. The earlier 41 bound concerns that stricter, coordinate-separable guard design. No actual prime occurrence is claimed.

## Exact replay

```js
const W=["4336324635","4336326435","4336542435","4354324635","4354362435","4354542435","4534324635","4534362435","4534542435","6136324635","6136326435","6136362435","6136542435","6154362435","6316324635","6316326435","6316362435"], mod=(a,p)=>(a%p+p)%p;
const is=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(is);
const S=Array.from({length:58},(_,i)=>i-18),base=[2,3,5,7,11].map(p=>[p,1349%p]);
function A(w){let s=-18;return new Set([s,...Array.from("4653"+w,g=>s+=Number(g))]);}
const B=W.map(A),U=new Set(B.flatMap(a=>[...a]));
const oldOK=s=>base.every(([p,r])=>mod(r+2*s,p));
function opt(A,P){
 const holes=S.filter(x=>oldOK(x)&&!A.has(x));let dp=new Map([[0,[]]]);
 for(let p of P){
  const nd=new Map(dp);
  for(let a=0;a<p;a++){
    if([...A].some(s=>mod(s-a,p)===0))continue;
    const mask=holes.reduce((z,x,i)=>z|(mod(x-a,p)===0?1<<i:0),0);
    for(let [z,L] of dp){let y=z|mask;if(y!==z&&(!nd.has(y)||nd.get(y).length>L.length+1))nd.set(y,[...L,[p,a]]);}
  }dp=nd;
 }
 return dp.get((1<<holes.length)-1);
}
const menu=primes(37).filter(p=>p>11), phases=B.map(A=>opt(A,menu));
if(phases.some(a=>!a)||phases.map(a=>a.length).join()!=="6,6,6,7,7,7,6,6,6,6,7,6,6,7,5,6,6")throw Error("37");
if(B.filter(A=>!opt(A,menu.slice(0,-1))).length!==5)throw Error("31");
const hard=B[4],any=opt(hard,primes(89).filter(p=>p>11));
if(W[4]!=="4354362435"||!any||any.length!==7)throw Error("seven lower bound");
const all=primes(255), M=all.reduce((a,p)=>a*BigInt(p),1n);
function lift(p,r){let q=BigInt(p),b=M/q,t=0n;while((b*t)%q!==BigInt(r))t++;return b*t;}
const sites=new Set();
for(let i=0;i<B.length;i++){
 const A=B[i], chosen=new Map(base);
 for(const [p,a] of phases[i])chosen.set(p,mod(-2*a,p));
 for(const p of all)if(!chosen.has(p)){let r=0;while([...A].some(s=>mod(r+2*s,p)===0))r++;if(r===p)throw Error("phase");chosen.set(p,r);}
 const t=[...chosen].reduce((s,[p,r])=>s+lift(p,r),0n)%M+BigInt(2*i+1)*M;
 for(const s of S){let n=t+2n*BigInt(s);let zero=all.some(p=>n%BigInt(p)===0n);if(zero===A.has(s))throw Error("lift");if(!zero)sites.add(n);}
}
if(sites.size!==255||U.size!==19)throw Error("common parameter");
```
