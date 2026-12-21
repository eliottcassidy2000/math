// WITHDRAWN AS A CERTIFICATE: modes 1 and 2 use an invalid skip-mass bound.
// The width 266 is a historical output of that incorrect model, not a verified panel bound.
// Companion to the three-append skip-matching and joint-rails proof in fff0b2c3c161e686721b50d999d844f707db1f2d.
// 2^21 old prefixes, each with three positive hypothetical gaps independently
// bounded by the three actual next half-gaps. No earlier hypothetical history.
// Width 266 is sufficient and sharp for the tested hybrid criterion, taking
// the final position of a shorter old edge if fewer old entries are available.
// Four small prefixes are certified by literal three-gap enumeration instead.
// Expected result: {"mode":2,"maxh":161,"best":266,"witness":[1319942,20831299,12,105,12],"exceptions":[7,23,29,53],"bad":[]}
const replay = (Q,W,mode)=>{
let N=Math.ceil(2*(Q+10)*Math.log(Q+10)),s=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;i<=N&&p.length<Q+4;i+=2)if(!s[i])p.push(i);
const e=new Uint16Array(W+1),m=new Uint32Array(W+4),k=new Uint32Array(W+4),o=new Uint16Array(W+4),c=new Uint16Array(W+4),u=new Uint16Array(W+1);
function direct(w,a,b,c){for(let j=1;j<=a;j++){let y=[j];for(let i=0;i<w;i++)y.push(Math.abs(y[i]-e[i]));if(y[w]>1)return false;for(let h=1;h<=b;h++){let z=[h];for(let i=0;i<=w;i++)z.push(Math.abs(z[i]-y[i]));if(z[w+1]>1)return false;for(let h=1;h<=c;h++){let x=h;for(const z0 of z)x=Math.abs(x-z0);if(x>1)return false;}}}return true;}
function check(w,a,b,d){
 for(let i=w;i<w+4;i++)m[i]=k[i]=o[i]=c[i]=0; c[w]=c[w+1]=1;
 for(let i=w-1;i>=0;i--){const x=e[i];m[i]=Math.max(m[i+1],x+m[i+2]);k[i]=Math.max(k[i+2],x+k[i+4]);c[i]=1+c[i+2];o[i]=(x&1)?c[i+2]-o[i+2]:o[i+2];}
 function bound(i){const parity=Math.min(o[i],c[i]-o[i])+Math.min(o[i+1],c[i+1]-o[i+1]);return mode===0?Math.ceil(m[i]/2):mode===1?k[i]+k[i+1]:Math.max(parity,k[i]+k[i+1]);}
 if(b>1+m[0]||d>1+bound(0))return false;
 let l=1,r=a;
 for(let i=0;i<w;i++){const x=e[i];if(x>1+m[i+2]||r>1+bound(i+2))return false;
  const ll=x<l?l-x:x>r?x-r:0;r=Math.max(Math.abs(x-l),Math.abs(x-r));l=ll;
 }
 return r<=1;
}
let best=161, witness, exceptions=[], bad=[], maxh=0;
for(let j=0;j<Q;j++){
 let x=(p[j+1]-p[j])/2;const full=Math.min(j+1,W+1);
 for(let i=0;i<full;i++){const v=e[i];e[i]=x;x=Math.abs(x-v);if(e[i]>1){maxh=Math.max(maxh,i+1);if(i>=161)throw Error("Lost binary tail");}}
 const a=(p[j+2]-p[j+1])/2,b=(p[j+3]-p[j+2])/2,c=(p[j+4]-p[j+3])/2;
 let w=Math.min(best,j+1),ok=check(w,a,b,c);
 while(!ok&&w<Math.min(j+1,W)){w++;ok=check(w,a,b,c);}
 if(!ok){if(w===j+1&&direct(w,a,b,c))exceptions.push(p[j+1]);else if(bad.length<10)bad.push([p[j+1],w,a,b,c]);}
 else if(w>best){best=w;witness=[j+1,p[j+1],a,b,c];}
}
return {mode,maxh,best,witness,exceptions,bad};
};
const r=replay(2**21,525,2);
if(r.best!==266||r.maxh!==161||r.witness[1]!==20831299||r.exceptions.join()!=='7,23,29,53'||r.bad.length)throw Error(JSON.stringify(r));
console.log(r);
