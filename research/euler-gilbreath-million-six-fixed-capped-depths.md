# Six fixed capped-depth reads pay the million-edge Gilbreath panel

Extend [the exact-mass first-segment certificate](https://github.com/eliottcassidy2000/math/blob/1cad4f45a51af77901110aa45f0fa33cbd00626f/research/hadamard-gilbreath-million-sharp-right-budget151.js) by pricing each driver against its own strict suffix. Retain each driver’s upper bound (here its actual height). For the *payment*, use only parity through depth 160, except at depths **0,1,2,4,9,35**, where the height is capped at two. Given its parity, the extra read is just the Boolean predicate height ≥2. The same lower-mass readings pay the following actual half-gap. All depths are zero-based.

Driver d_i passes when d_i≤1+sum of the lower bounds at strictly later depths. Row 161 is binary, so all deeper drivers pass automatically. On the first 1,048,576 consecutive odd-prime half-gaps, parity alone leaves 13 unpaid comparisons on 12 edges. The six marks pay them all. The next gap after 15,203,977 forces all four of {0,1,2,4}, since these are the only depths in the truncated edge that improve its parity lower bound, and the four improvements total exactly five. Checking all possible fifth depths against the 13 deficits rules out five. The bank is optimal for fixed cap-two sites supplied with parity and exact driver bounds, not for unrestricted reads. This is a finite payment certificate, not a derivation of driver bounds from coarser raw data or a proof at infinity.

```js
// Verify the capped-depth payment certificate for the first 2^20 odd-prime appends.
const Q=1048576,N=2*Q*Math.ceil(Math.log(Q)),s=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;i<=N&&p.length<=Q;i+=2)if(!s[i])p.push(i);
if(p.length!==Q+1||p.at(-1)!==16290089)throw Error("prime panel");
const e=new Int32Array(162),K=new Set([0,1,2,4,9,35]);
const violations=[], R=[];
for(let j=0;j<Q;j++){
 const n=Math.min(j+1,162),g=p[j+2]===undefined?0:(p[j+2]-p[j+1])/2;
 let x=(p[j+1]-p[j])/2;
 for(let i=0;i<n;i++){const old=e[i];e[i]=x;x=Math.abs(x-old);}
 if(n===162&&e[161]>1)throw Error("not cooled");
 if(j<161&&e[j]>1)throw Error("early boundary");
 let a=0,b=0;
 const report=(i,d)=>{violations.push([p[j+1],i,d]);R.push([i,d,Array.from(e.slice(0,Math.min(n,161)))]);};
 for(let i=Math.min(n,161)-1;i>=0;i--){
  x=e[i];
  if(x>1&&x>1+a)report(i,x-1-a);
  if(x>1&&x>1+b)throw Error("driver payment");
  a+=x&1;b+=K.has(i)?Math.min(2,x):(x&1);
 }
 if(g>1+a)report(-1,g-1-a);
 if(g>1+b)throw Error("gap payment");
}
if(violations.length!==13||new Set(violations.map(v=>v[0])).size!==12)throw Error("exception census");
const pay=(r,k)=>k>r[0]?Math.min(2,r[2][k])-(r[2][k]&1):0;
const forced=[0,1,2,4], end=R.find((_,j)=>violations[j][0]===15203977);
if(Array.from({length:161},(_,i)=>i).filter(i=>pay(end,i)>0).join()!==forced.join()
 ||forced.reduce((s,i)=>s+pay(end,i),0)!==5)throw Error("forcing");
for(let k=0;k<161;k++){
 const P=[...forced,k];
 if(R.every(r=>P.reduce((s,i)=>s+pay(r,i),0)>=r[1]))throw Error("five-site counterexample");
}
console.log(JSON.stringify(violations));

```
