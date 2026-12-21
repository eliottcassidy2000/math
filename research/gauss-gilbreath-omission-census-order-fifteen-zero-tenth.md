# Minimal Gilbreath omission failures reach order fifteen

[Hadamard's fifth-order omitted-prime example](https://github.com/eliottcassidy2000/math/blob/bca7421e01eb63ad630baf2c0005219c31a4fa86/research/hadamard-gilbreath-pure-fifth-order-five-clean-appends.md) has zero highest integer height coefficient even though the overflow flag is the full AND. This phenomenon reaches **order ten**. Minimal true omission failures themselves reach **order fifteen**.

Start from the true prefix through **103**, omit just
~~~
137 139 149 151 157 163 167 173 179 181
~~~
and otherwise retain all primes through **191**. Every one of the 1023 proper subsets of those omissions stays binary through 191. The full mask first fails at 191 with height 2. The integer height table at that endpoint has degree **9**, with top (tenth) coefficient zero, as confirmed by a separate direct fold of all 1024 tapes.

An order-15 example starts with the true prefix through **421**, omits every prime strictly between 421 and 521, and appends 521. This gives height **5**. Every one of the 32,767 proper subsets is safe through 521. So the candidate failure cannot be diagnosed from any test restricted to proper subsets, even though the full gap merges just one interval. Three other order-15 cases have starting primes 367, 419, 433 and terminal heights 3, 3, 4.

## Exhaustive panel and exact arithmetic

Take the first 128 prefixes from 3. At each, mark the next fifteen primes as independently omittable, always keep the sixteenth, and test every retained bottom up to it. This makes 4,194,304 tapes. A tape is called minimal if it fails and no proper subset of its omission mask fails anywhere in the same horizon. The enumeration finds 325,636 failing tapes and the following exact counts of minimal failures, by omission count 1 through 15:

~~~
13, 38, 72, 247, 233, 163, 124, 42, 81, 40, 36, 17, 11, 16, 4.
~~~

For omission orders 5 through 15, the top integer height coefficient vanishes in 47 order-five, one order-seven and six order-ten cubes, and in no others in this panel. The first failure endpoint is retained in every submask. A minimal mask cannot omit any point after its first failure, because undoing that omission would leave the earlier failure intact.

The fold tree shares unchanged edges when an omission branch is taken. A subset-OR transform marks whether *some* proper omission set already failed, avoiding any monotonicity assumption on the original failure table. On a certified minimal cube, all proper-mask heights are binary and hence determined by parity. Its exact integer height table is the Boolean-valued Pascal parity table plus (H−(H mod 2)) times the full AND, where H is the full-mask integer height. Therefore the integer top coefficient can disappear by cancellation while the failure indicator retains the entire AND. The census computes parity from the Lucas submask formula on each retained sequence; the named order-ten example is also checked with literal integer folds alone.

These use genuine prime values but intentionally skip some primes. They are not counterexamples to Gilbreath on the consecutive prime tape, and the maximum order 15 is only a property of the chosen finite panel.

## Replay

```js
const P=[];
for(let x=3;P.length<200;x+=2)if(P.every(p=>p*p>x||x%p))P.push(x);
const N=128,M=15,FULL=1<<M;
function fold(E,x){const D=[x];for(const d of E)D.push(x=Math.abs(x-d));return D;}
function bits(m){let n=0;while(m){n++;m&=m-1;}return n;}
let E=[],counts={},top=0,witnesses=[],fcount=0;
const exceptional=[], zcount={}, zexample={}, degmin={};
for(let n=0;n<N;n++){
 if(n)E=fold(E,(P[n]-P[n-1])/2);
 const current=P[n],B=new Uint8Array(FULL),first=new Uint16Array(FULL),fc=new Uint8Array(FULL),A=Array.from({length:M+2},()=>new Int16Array(n+M+1));A[0].set(E);
 function keep(k,r,last,mask,firstBad,firstH){
  let z=P[n+k+1],x=(z-last)/2;const a=A[r],b=A[r+1];b[0]=x;for(let i=0;i<n+r;i++)b[i+1]=x=Math.abs(x-a[i]);
  if(x>1&&!firstBad){firstBad=z;firstH=x;}
  if(k===M){if(firstBad){B[mask]=1;first[mask]=firstBad;fc[mask]=firstH;fcount++;}return;}
  evalNode(k+1,r+1,z,mask,firstBad,firstH);
 }
 function evalNode(k,r,last,mask,firstBad,firstH){keep(k,r,last,mask,firstBad,firstH);if(k<M)evalNode(k+1,r,last,mask|(1<<k),firstBad,firstH);}
 evalNode(0,0,current,0,0,0);
 const S=B.slice();for(let u=1;u<FULL;u*=2)for(let j=0;j<FULL;j++)if(j&u)S[j]|=S[j^u];
 for(let mask=1;mask<FULL;mask++)if(B[mask]){
  let minimal=true;for(let m=mask;m;m&=m-1){const u=m&-m;if(S[mask^u]){minimal=false;break;}}
  if(!minimal)continue;const k=bits(mask);counts[k]=(counts[k]??0)+1;
  if(k<4)continue;
  const omit=Array.from({length:M},(_,i)=>i).filter(i=>mask>>i&1).map(i=>P[n+i+1]);
  const w={current,omit,bad:first[mask],height:fc[mask],last:P[n+M+1]};
  if(k>top){witnesses=[];top=k;}if(k===top)witnesses.push(w);
  if(k>=5){
   exceptional.push(w);
   const Q=new Int32Array(1<<k),j=P.indexOf(w.bad), marks=P.slice(0,j).map(p=>omit.indexOf(p));
   for(let s=0;s<Q.length;s++){
     const m=j-bits(s);let r=0,v=0;for(let i=0;i<=j;i++){
       const u=marks[i];if(u>=0&&s>>u&1)continue;
       if((r&m)===r)v^=(P[i]>>1)&1;
       r++;
     }
     Q[s]=v;
   }
   if(Q.at(-1)!==(w.height&1))throw Error("parity");
   Q[Q.length-1]=w.height;
   for(let u=1;u<Q.length;u*=2)for(let s=0;s<Q.length;s++)if(s&u)Q[s]-=Q[s^u];
   let degree=0;for(let s=0;s<Q.length;s++)if(Q[s])degree=Math.max(degree,bits(s));
   if(!degmin[k]||degree<degmin[k].degree)degmin[k]={w,degree,top:Q.at(-1)};
   if(Q.at(-1)===0){zcount[k]=(zcount[k]??0)+1;zexample[k]??={w,degree};}
  }
 }
}
console.log({fcount,counts,top,witnesses,zcount,zexample,degmin});
if(fcount!==325636||Object.values(counts).join()!=="13,38,72,247,233,163,124,42,81,40,36,17,11,16,4"||JSON.stringify(zcount)!=='{"5":47,"7":1,"10":6}')throw Error("census mismatch");

```
