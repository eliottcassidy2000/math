# Arbitrary factorial-moment reads at the 33,331 crossover

The [sharp initial-segment allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/6a4d60079825d0c0e5cf120345cfcc8d929f2b55/abstract-concepts/gilbreath-frozen-cohorts-all-order-sharp-moment-envelopes.md) uses six winner moments and seven runner-up moments. If arbitrary nonconsecutive factorial orders are allowed, the minimum stays **(6,7)** but consecutive reads are not necessary.

* All **462** five-read menus on the 0-hit side admit a losing alternative even against the full actual runner-up.
* All **210** six-read menus on the 1-hit side admit a winning alternative even against the full actual winner.
* Menus **{1,2,3,4,5,11}** and **{1,2,3,4,5,6,10}** jointly certify the correct order.

Cohort mass is known free, and possible integer counts range from 0 to 11−g for cohort g. The hypothetical distributions can have rational weights. No assertion is made about which alternatives arise as physical CRT prefixes, about other kinds of linear read (such as [individual bin reads](https://github.com/eliottcassidy2000/math/blob/e0589c543fb74657068636d9651cccbdc8475054/research/heraclitus_gilbreath_frozen_cohorts_exact_named_bin_budgets.md)), or about joint constraints between cohorts. For adaptive choice of factorial orders, follow the true transcript and use the counterexample for its queried subset.

The integer replay builds the [cap-359 weights and clean continuation](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md). For the negative results, a floating-point search only proposes supports for alternative laws. Bareiss elimination verifies nonnegative rational weights and every moment equation; the sign of the reversed comparison is checked in exact integers. Every menu has a witness, so numerical rejection cannot give a false certificate. Smaller menus can be enlarged to the tested sizes and are therefore excluded too. For the positive result, interpolate the integer clearance table in each stated binomial basis. Exact grid checks give a minorant for the winner and a majorant for the runner-up. Their moment-determined integrals are in strict order. This extends the [two-moment interpolation attack](https://github.com/eliottcassidy2000/math/blob/04f6187e3abd1a8532b25c8a7f7214589cd26e69/research/ramanujan-gilbreath-frozen-cohorts-sharp-two-moment-completion-envelopes.md) to sparse menus without assuming that a single ordinary divided difference fixes the error sign.

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365], P=[];
for(let p=2;p<=33331;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}


const F=Array(12).fill(0);F[0]=1;
for(let p of P)if(p>359)for(let j=11;j>=1;j--)F[j]+=j*(F[j-1]-F[j])/(p-12);
const cmb=(n,k)=>{let a=1;if(k>n)return 0;for(let j=0;j<k;j++)a=a*(n-j)/(j+1);return a;};
function groups(M,k){
 let out=[];function f(v,L){if(L.length===k){out.push(L);return;}for(let j=v;j<=M-k+L.length+1;j++)f(j+1,[...L,j]);}f(0,[]);return out;
}
function weights(A,k){
 for(let i=0;i<k;i++){let j=i;for(let h=i+1;h<k;h++)if(Math.abs(A[h][i])>Math.abs(A[j][i]))j=h;
 if(Math.abs(A[j][i])<1e-13)return null;[A[i],A[j]]=[A[j],A[i]];
 for(let h=i+1;h<k;h++){const u=A[h][i]/A[i][i];for(let c=i+1;c<=k;c++)A[h][c]-=u*A[i][c];}
 }
 const v=Array(k).fill(0);for(let i=k-1;i>=0;i--){v[i]=A[i][k];for(let c=i+1;c<k;c++)v[i]-=A[i][c]*v[c];v[i]/=A[i][i];if(v[i]<-1e-9)return null;}return v;
}

const H=Array(12).fill(0n);H[0]=1n;
for(let p of P)if(p>359)for(let j=11;j>=0;j--)H[j]=BigInt(p-12-j)*H[j]+(j?BigInt(j)*H[j-1]:0n);
const intc=(n,k)=>BigInt(Math.round(cmb(n,k)));
function invsolve(A,k){
 let prev=1n;
 for(let i=0;i<k-1;i++){
   let j=i;while(j<k&&!A[j][i])j++;if(j===k)return null;
   [A[i],A[j]]=[A[j],A[i]];
   const d=A[i][i];
   for(let h=i+1;h<k;h++){
     for(let t=i+1;t<=k;t++){const v=A[h][t]*d-A[h][i]*A[i][t];if(v%prev)throw Error("Bareiss");A[h][t]=v/prev;}
     A[h][i]=0n;
   }prev=d;
 }
 const d=A[k-1][k-1];if(!d)return null;
 const a=Array(k).fill(0n);
 for(let i=k-1;i>=0;i--){let v=d*A[i][k];for(let h=i+1;h<k;h++)v-=A[i][h]*a[h];if(v%A[i][i])throw Error("back");a[i]=v/A[i][i];}
 return d<0n?[a.map(x=>-x),-d]:[a,d];
}
const truth=W.map(w=>w.reduce((s,x,i)=>s+x*H[i],0n)), truthF=W.map(w=>w.reduce((s,x,i)=>s+Number(x)*F[i],0));
const summaries=[];
for(const [g,k] of [[0,5],[1,6]]){
 const M=11-g,w=W[g].slice(0,M+1), Z=Number(w.reduce((a,b)=>a+b,0n)), I=groups(M,k+1);let tested=0;
 const Mo=Array.from({length:M+1},(_,k)=>w.reduce((s,u,j)=>s+u*intc(j,k),0n)), mu=Mo.map((u,k)=>Number(u)/(Z*cmb(M,k)));
 for(const reads of groups(M-1,k).map(a=>[0,...a.map(x=>x+1)])){
 let ok=false;
 for(const nodes of I){
   const V=weights(reads.map(o=>[...nodes.map(j=>cmb(j,o)/cmb(M,o)),mu[o]]),k+1);
   if(!V)continue;
   const f=V.reduce((s,x,i)=>s+x*F[nodes[i]],0)*Z;
   if(g===0?f>=truthF[1]*0.99999999:f<=truthF[0]*1.00000001)continue;
   const S=invsolve(reads.map(o=>[...nodes.map(j=>intc(j,o)),Mo[o]]),k+1);if(!S)continue;
   const [A,d]=S;if(A.some(x=>x<0n))continue;
   for(const o of reads)if(A.reduce((s,x,i)=>s+x*intc(nodes[i],o),0n)!==d*Mo[o])throw Error("infeasible");
   const h=A.reduce((s,x,i)=>s+x*H[nodes[i]],0n);
   if(g===0?h<truth[1]*d:h>truth[0]*d){ok=true;break;}
 }
 if(!ok)throw Error("no certificate "+g+" "+reads);
 tested++;
 }
 summaries.push([g,k,tested]);
}
const alts=[[0,[0,1,2,3,4,5,11],[5,6,7,8,9,10,11]], [1,[0,1,2,3,4,5,6,10],[0,4,5,6,7,8,9,10]]];
const DS=[];
for(const [g,reads,nodes] of alts){
 const [A,d]=invsolve(nodes.map(j=>[...reads.map(o=>intc(j,o)),H[j]]),reads.length);
 function approx(j){return A.reduce((s,x,i)=>s+x*intc(j,reads[i]),0n)}
 for(let j=0;j<=11-g;j++)if(g===0?approx(j)>H[j]*d:approx(j)<H[j]*d)throw Error("no dual certificate "+g);
 DS.push([W[g].reduce((s,x,j)=>s+x*approx(j),0n),d]);
}
if(DS[0][0]*DS[1][1]<=DS[1][0]*DS[0][1])throw Error("alternate menus do not certify ranking");
console.log({summaries,alts});

```

These are CRT completion counts, not prime-packet probabilities.
