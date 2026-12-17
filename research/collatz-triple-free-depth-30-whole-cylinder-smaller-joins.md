# Smaller-source joins on the 59 triple-free depth-30 Collatz cylinders

This applies the [shared ternary cylinder compiler](./collatz-shared-ternary-cylinder-forward-reverse-census.md) to Fermat's [59 classes](https://github.com/eliottcassidy2000/math/blob/4a19181a4058de04edf17577e92d1ec3fcb3340f/research/fermat-collatz-no-111-nondescending-lift-sharp-growth.md). Each class fixes a length-30 word without 111 and with no shorter prefix of slope below 1. The positive carry makes these actual non-descending classes, not just an asymptotic slope model.

With up to 12 reverse shortcuts at any of the first 30 landings, **every positive lift in 15 of the 59 dyadic classes** has a fresh smaller-source join. For a depth-12 ternary refinement, **19,251,675 / 31,355,019** refined classes are covered in full. Of those, **4,728,294** need a nonzero landing in this bank. The remaining 12,103,344 are not counterexamples; this is a finite bank of contracting receipts, not an all-length classification or allowance of every finite exceptional expanding receipt.

## Exact least-lift check

For the same seed n=r+2^30 z, the incoming root is x=(D+U z)/3^s. A residue class z ≡ a (mod m) records all the integrality and parity conditions. For a contracting receipt let V=3^s 2^30−U>0. Then the necessary and sufficient height check is

    z ≥ max(0, ceil((3^s−D)/U), ceil((3^s(1−r)+D)/V)).

For V=0 the second inequality is a constant-in-z check; on an integral class strict inequality suffices. The replay tracks this threshold, not just the slope. All accepted receipts in this particular bank have integral threshold zero, so none loses its least positive lift. Each accepted root is positive and strictly smaller than the seed, and joins at or before depth 30 without a preceding forward drop.

```js
const replay=(()=>{
function audit(H,R) {
 const P=Array.from({length:Math.max(H,R)+1},(_,i)=>3**i);
 function words(h){ const out=[];for(let r=0;r<2**h;r++){
   let u=r,b=0,s=0;const pref=[[0,0,0,0]];
   for(let j=0;j<h;j++){const e=u&1;u=e?(3*u+1)/2:u/2;b=e?3*b+2**j:b;s+=e;pref.push([u,b,s,e]);}
   out.push({r,pref});
 }return out;}
 const W=words(R).filter(w=>w.pref[R][3]===1); // shorter words also generated below
 const packets=[];for(let k=1;k<=R;k++)for(const w of (k===R?W:words(k).filter(w=>w.pref[k][3]===1))) {const [u,b,s,e]=w.pref[k];packets.push([k,b,s,e]);}
 // At a landing with an odd incoming edge, a fresh reverse branch starts even instead.
 for(let k=1;k<=R;k++)for(const w of words(k).filter(w=>w.pref[k][3]===0)){const [u,b,s,e]=w.pref[k];if(s)packets.push([k,b,s,e]);}
 const inv=(a,m)=>{let t=0,nt=1,r=m,nr=a%m;while(nr){const q=Math.floor(r/nr);[r,nr]=[nr,r-q*nr];[t,nt]=[nt,t-q*nt];}return (t%m+m)%m;};
 const iv=Array.from({length:H+R+1},(_,j)=>P.map(m=>m===1?0:inv(2**j,m)));
 let fw=0,remaining=0,zero=0,all=0;const byJ=new Array(H+1).fill(0);
 const board=new Uint8Array(P[R]), exact=new Uint8Array(P[R]);let exZero=0,exRemaining=0,maxStart=0;
 function limited(){
 let cur=[{r:0,pref:[[0,0,0,0]],run:0}];
 for(let j=0;j<H;j++){
 const nxt=[];
 for(const w of cur)for(const h of [0,1]){
 const [u,b,t]=w.pref[j]; const U=u+P[t]*h,e=U%2,n=t+e,run=e?w.run+1:0;
 if(run>2||P[n]<2**(j+1))continue;
 const add=h*2**j;
 const pref=w.pref.map(([v,c,s,f],i)=>[v+add/2**i*P[s],c,s,f]);
 pref.push([e?(3*U+1)/2:U/2,e?3*b+2**j:b,n,e]);
 nxt.push({r:w.r+add,pref,run});
 }
 cur=nxt;
 } return cur;
}
for(const w of limited()){
   if(w.pref.slice(1).some((p,i)=>P[p[2]]<2**(i+1)))continue;
   fw++;board.fill(0);exact.fill(0);let left=P[R],exLeft=P[R];
   for(let i=0;i<=H&&exLeft;i++){
     const [u,b,t,e]=w.pref[i];
     for(const [k,c,s,l] of packets){if(i&&l===e)continue;
       const D=2**k*u-c;if(2**k*P[t]>2**i*P[s] || (2**k*P[t]===2**i*P[s] && D>=w.r*P[s]))continue;
       if(D%P[Math.min(t,s)])continue;
       const m=P[Math.max(0,s-t)];let a=m===1?0:(((-D/P[t]%m)*iv[k+H-i][s-t])%m+m)%m;
       const U=BigInt(2**(k+H-i))*BigInt(P[t]), V=BigInt(P[s])*BigInt(2**H)-U;
       function ceil_pos(n,d){return n<=0n?0:Number((n+d-1n)/d);}
       let z0=Math.max(ceil_pos(BigInt(P[s])-BigInt(D),U),V===0n?0:ceil_pos(BigInt(P[s])*(1n-BigInt(w.r))+BigInt(D),V));
       maxStart=Math.max(maxStart,z0);
       for(let j=a+m*Math.max(0,Math.ceil((z0-a)/m));j<exact.length;j+=m)if(!exact[j]){exact[j]=1;exLeft--;}
       for(let j=a;j<board.length;j+=m)if(!board[j]){board[j]=1;left--;byJ[i]++;}
     }
   }
   if(!left)zero++;if(left===P[R])all++;remaining+=left;exRemaining+=exLeft;if(!exLeft)exZero++;
 }
 return {H,R,fw,remaining,den:2**H*P[R],zero,all,byJ,exZero,exRemaining,maxStart};
}
return [[30,12]].map(([H,R])=>audit(H,R));
})();
if(replay[0].fw!==59||replay[0].exZero!==15||replay[0].exRemaining!==12103344||replay[0].maxStart!==0)throw Error(JSON.stringify(replay));
console.log(replay);
```
