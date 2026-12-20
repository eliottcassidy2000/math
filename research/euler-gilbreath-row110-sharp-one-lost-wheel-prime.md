# Sharp largest modulus for the rooted seed with one missing wheel prime

The finite [ordinary zero-query frontier](https://github.com/eliottcassidy2000/math/blob/7ac17f88ddb02ad11702934bbe01e9e97965a648/research/gauss-gilbreath-nine-test-panel-sharp-1409-cutoff.md) uses maximum modulus as low as 1223. Ask instead that deleting any one named prime test from the bank (globally, at all candidate positions) still certifies the **exact rooted row 110** from the same 262,144 standard bands/parities and starting prime 3, without an exact gap or endpoint read. The least possible largest test prime is **1,039,169**.

**Necessity.** At zero-based raw sites 224668 and 224669, change (3,10) to (5,8), preserving the bands, parity, and the endpoints. Exactly one candidate prime position changes, from 3,117,503 to 3,117,507 = 3 × 1,039,169. Eight cells at row 110 change. Both factors must therefore be in any one-deletion-robust panel, even if a final endpoint were supplied.

**Sufficiency.** Test all odd primes through C=1,039,169. The upper band endpoints bound every proposed odd position by U=4,151,203<5C. If a composite survives, every prime divisor at most C must be the lost prime. A product of two factors greater than C exceeds U. If a factor greater than C appears at all, the only possible other factor is 3 (since U<5C and all positions are odd). Thus losing 3 is covered by true primes, powers of 3 and composites 3r with prime r>C. All other losses are covered by the separate superset of true primes and all odd prime powers.

Use [one-sided frontier composition](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md) to check each of those two supersets. Against the prime reference, a flip changes cumulative displacement by plus or minus 4 in the prime coordinate. The replay enumerates every primitive excursion between successive returns to zero and checks that no open displacement is viable at the terminal layer. It then enumerates disjoint combinations of the primitive intervals, keeping them together while a future edit can enter the live discrepancy's ancestor window. At depth t and rightmost discrepancy index r, the next prospective raw edit may safely be separated if it is at least r+t+2. The maximum of these bounds is kept over every active combination. Cross-group choices thus cannot enter the same gate while both remain live. Within groups every feasible disjoint combination is checked. The loss-of-3 family coalesces by row 85, with 765 primitive excursions and 1,238 nonempty grouped checks. The prime-power family coalesces by row 50, with 24 checks. Both preserve the rooted wall before coalescence.

**Sharp coalescence at the optimum ceiling.** The same (3,10) to (5,8) swap at indices 235568–235569 replaces 3,279,743 by 3,279,747 = 3 × 1,093,249. It survives loss of 3 at cutoff C and first rejoins at row 85. The exact row-110 seed follows from row 85, and the common row at 112 is binary as in the ordinary certificate. This does not claim an optimum number of tests.

## Exact replay

```js
function run(){
const N=262144,D=110,F=new Uint32Array(5200000),P=[];
for(let p=2;p<F.length;p++)if(!F[p]){if(P.length<N+2)P.push(p); for(let j=p*p;j<F.length;j+=p)if(!F[j])F[j]=p;}
const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2), flip=x=>x<3?0:(((x-3)&2)?-2:2);
const R=[raw]; for(let t=1;t<=D;t++) R.push(R.at(-1).slice(1).map((v,i)=>Math.abs(v-R.at(-1)[i])));
function effect(i,j,f){
 let a=Math.max(0,i-D),b=Math.min(N,j+D+1),x=raw.slice(a,b),o=[];
 x[i-a]+=f;x[j-a]-=f;
 for(let t=1;t<=D;t++){for(let k=0;k<x.length-t;k++)x[k]=Math.abs(x[k]-x[k+1]);let score=0,where=[];
 for(let k=0;k<x.length-t;k++)if(x[k]!==R[t][a+k]){score++;if(t===110)where.push([a+k,R[t][a+k],x[k]]);}
 if(t===110||t===127||t===128||!score)o.push([t,score,where]);if(!score)break;}
 return o;
}
function factors(v){let o=[];while(v>1){let q=F[v]||v;o.push(q);while(v%q===0)v/=q;}return o;}


const w1=effect(224668,224669,2),w2=effect(235568,235569,2);
 if(String(w1[0].slice(0,2))!=="110,8"||String(w2[0].slice(0,2))!=="85,0"||String(factors(P[224670]+4))!=="3,1039169"||String(factors(P[235570]+4))!=="3,1093249")throw Error([w1,w2]);
 const cutoff=1039169, U=3+raw.reduce((s,x)=>s+2*(x+Math.max(0,flip(x))),0);
if(U>=5*cutoff||U>=F.length)throw Error(U);
const pp=new Uint8Array(U+1), ac3=new Uint8Array(U+1);
for(const q of P){if(q*q>U)break;if(q===2)continue;
 for(let v=q*q;v<=U;v*=q){pp[v]=1;if(q===3)ac3[v]=1;}
}
for(let m=cutoff+2;3*m<=U;m+=2)if(!F[m])ac3[3*m]=1;
function check(ac){
 let active=[],pieces=[],maxActive=0;
 for(let i=0;i<N;i++){
   const next=[],v=P[i+2],s=flip(raw[i])/2;
   function allowed(H){const z=v+4*H;return z>=3&&(!F[z]||ac[z]);}
   for(const [H,ed] of active){
     if(allowed(H))next.push([H,ed]);
     if(s){const k=H+s;if(!k)pieces.push([...ed,i]);else if(allowed(k))next.push([k,[...ed,i]]);}
   }
   if(s&&allowed(s))next.push([s,[i]]);active=next;
   maxActive=Math.max(maxActive,active.length);
 }
 if(active.length)return {active:active.slice(0,10),maxActive,closed:pieces.length};
 pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));let tot=0,groups=0,maxopts=0,life=0,memo=null;
 function f(ed){
   let a=ed[0],b=ed.at(-1),rmax=b+2;const x=new Uint8Array(D+b-a+2), y=x.slice();
   x.set(raw.subarray(a,b+1));for(const i of ed)x[i-a]+=flip(raw[i]);
   for(let t=1;t<=D;t++){
     const L=Math.max(0,a-1),U=Math.min(b,N-t-1);let l=U+1,r=L-1;const A=R[t-1],B=R[t];
     for(let j=L;j<=U;j++){const z=Math.abs((j>=a?x[j-a]:A[j])-(j<b?x[j+1-a]:A[j+1]));y[j-L]=z;
       if(z!==B[j]){l=Math.min(l,j);r=j;if(j===0&&z>1)return ["wall",t,z];}}
     if(r<l){if(t>life){life=t;memo=ed;}return rmax;}
     rmax=Math.max(rmax,r+t+2);x.set(y.subarray(l-L,r-L+1));a=l;b=r;
   }
   return ["bad",a,b,[...x.subarray(0,b-a+1)]];
 }
 for(let k=0;k<pieces.length;){let bar=pieces[k][0]+1,opts=[[]],j=k;
   for(;j<pieces.length&&pieces[j][0]<bar;j++){
    const q=pieces[j],n=opts.length;
    for(let r=0;r<n;r++){let v=opts[r];if(v.length&&v.at(-1)>=q[0])continue;
     const ed=v.concat(q),z=f(ed);if(typeof z!=="number")return {ed,z,closed:pieces.length,maxActive};opts.push(ed);bar=Math.max(bar,z);
    }
   }
   k=j;tot+=opts.length-1;groups++;maxopts=Math.max(maxopts,opts.length);
 }
 return {U,closed:pieces.length,tot,groups,maxopts,life,maxActive,memo, marks:(()=>{let h=0,o=[];let s=new Set(memo);for(let i=memo[0];i<=memo.at(-1);i++){if(s.has(i))h+=2*flip(raw[i]);if(h)o.push([i,P[i+2],P[i+2]+h,factors(P[i+2]+h)]);}return o;})()};
}
if(P.at(-1)!==3681151||R.some(a=>a[0]>1))throw Error("ref");return {cutoff, prime:!F[cutoff], a3:check(ac3),powersOnly:check(pp)};
}
const a=run();
if(!a.prime||a.a3.U!==4151203||a.a3.closed!==765||a.a3.tot!==1238||a.a3.groups!==527||a.a3.life!==85||a.powersOnly.closed!==24||a.powersOnly.life!==50)throw Error(JSON.stringify(a));
console.log(a);

```
