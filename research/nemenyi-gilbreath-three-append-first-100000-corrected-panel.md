# Corrected first 100,000 three-append rectangles

This replaces the invalid magnitude skip term in the [withdrawn earlier replay](https://github.com/eliottcassidy2000/math/blob/ab631226476ecfc0c64d11d52c063f2abd097745/research/weil-gilbreath-three-append-two-million-replay.js) with a sound lower bound. For the first **100,000** actual prefixes after 3, every three future positive half-gaps independently bounded by the corresponding three actual half-gaps are safe. **161 old entries** suffice in the uniform test, with four short prefixes handled by literal folds (ending at 7, 23, 29 and 53). The prime-3 empty edge passes directly. This is a sufficient width, not a sharpness claim. The present replay does not cover the claimed earlier two-million panel.

The corrected bound is max(P_i,ceil(M_i/2)), where M_i is the original adjacent old-edge matching on the suffix and P_i is the two-stride **parity** mass bound for the twice-folded suffix. Indeed each old edge weight is at most the sum of its first-layer endpoints. Summing over a matching uses each y_j at most once; since y_j<=z_j+z_(j+1), every second-layer site is then counted at most twice. Independently, reduction modulo two always gives z_j XOR z_(j+2)=d_j mod 2, even when both folds cross. Minimize the parity mass on each stride chain over its two phases. The two lower bounds both hold on the same tape.

As in the adjacent-matching test, a candidate overload on y at i is bounded above by d_i−1−M_(i+2), because y_i−y_(i+1)<=d_i; the corresponding overload on z is bounded above by U_i−1−max(P_(i+2),ceil(M_(i+2)/2)), where U_i bounds y_i by folding the full first-entry interval. At the last positions the binary exit of the previous fold supplies the missing bound. The replay checks the old tail is binary (the first common binary row in this smaller panel is 96), so success at the retained right boundary survives through the rest of the edge, one append at a time. The literal fallback checks the two intervening exits and the third exit directly. This resolves a finite panel independently of the [exact three-fixture transfer](./nemenyi-gilbreath-three-appends-exact-signed-edge-transfer.md), and is not a prime renewal theorem.

```js
const replay = (Q,W)=>{
let N=Math.ceil(2*(Q+10)*Math.log(Q+10)),s=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;i<=N&&p.length<Q+4;i+=2)if(!s[i])p.push(i);
const e=new Uint16Array(W+1),m=new Uint32Array(W+4),o=new Uint16Array(W+4),c=new Uint16Array(W+4),u=new Uint16Array(W+1);
function direct(w,a,b,c){for(let j=1;j<=a;j++){let y=[j];for(let i=0;i<w;i++)y.push(Math.abs(y[i]-e[i]));if(y[w]>1)return false;for(let h=1;h<=b;h++){let z=[h];for(let i=0;i<=w;i++)z.push(Math.abs(z[i]-y[i]));if(z[w+1]>1)return false;for(let h=1;h<=c;h++){let x=h;for(const z0 of z)x=Math.abs(x-z0);if(x>1)return false;}}}return true;}
function check(w,a,b,d){
 for(let i=w;i<w+4;i++)m[i]=o[i]=c[i]=0; c[w]=c[w+1]=1;
 for(let i=w-1;i>=0;i--){const x=e[i];m[i]=Math.max(m[i+1],x+m[i+2]);c[i]=1+c[i+2];o[i]=(x&1)?c[i+2]-o[i+2]:o[i+2];}
 function bound(i){const parity=Math.min(o[i],c[i]-o[i])+Math.min(o[i+1],c[i+1]-o[i+1]);return Math.max(parity,Math.ceil(m[i]/2));}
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
 if(!ok){if(direct(w,a,b,c))exceptions.push(p[j+1]);else if(bad.length<10)bad.push([p[j+1],w,a,b,c]);}
 else if(w>best){best=w;witness=[j+1,p[j+1],a,b,c];}
}
return {maxh,best,witness,exceptions,bad};
};

const r=replay(100000,450);
if(r.best!==161||r.maxh!==96||r.exceptions.join()!=="7,23,29,53"||r.bad.length)throw Error(JSON.stringify(r));
console.log(r);
```
