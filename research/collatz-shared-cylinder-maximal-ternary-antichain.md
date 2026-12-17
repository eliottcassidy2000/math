# Maximal ternary cylinders in the marked Collatz audit

The [16-forward, 8-reverse audit](collatz-shared-ternary-cylinder-forward-reverse-census.md) deletes 9,036,522 residue classes. The exact same deletion set uses just 5,984 disjoint maximal ternary cylinders: at depths 0,1,2,4 the counts are 681,1433,1730,2140, with zero at all other depths. For each forward word, ternary cylinders are nested or disjoint, so the maximal fully deleted ones are a unique minimum exact cylinder cover. A coarse cylinder can have different individual witness tapes on its children. The compression is for membership, not for recovering one uniform backward witness, and no new seed classes are deleted. This is the source's sufficiently-large-seed convention, not a claim about unbounded Collatz or finite interval exceptions.

Given the original board, merge full triples bottom-up, retaining the forward-word label. Siblings at depth d share their remainder modulo 3^(d−1). If N_d counts the full nodes at depth d, N_d−3N_(d−1) counts the maximal nodes there. This gives the following exact replay.

```js
const r=(()=>{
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
 const depths=Array(R+1).fill(0),nodes=Array(R+1).fill(0);let fw=0,remaining=0,zero=0,all=0;const byJ=new Array(H+1).fill(0);
 const board=new Uint8Array(P[R]);
 for(const w of words(H)){
   if(w.pref.slice(1).some((p,i)=>P[p[2]]<2**(i+1)))continue;
   fw++;board.fill(0);let left=P[R];
   for(let i=0;i<=H&&left;i++){
     const [u,b,t,e]=w.pref[i];
     for(const [k,c,s,l] of packets){if(i&&l===e)continue;
       const D=2**k*u-c;if(2**k*P[t]>2**i*P[s] || (2**k*P[t]===2**i*P[s] && D>=w.r*P[s]))continue;
       if(D%P[Math.min(t,s)])continue;
       const m=P[Math.max(0,s-t)];let a=m===1?0:((-D/P[t]*iv[k+H-i][s-t])%m+m)%m;
       for(let j=a;j<board.length;j+=m)if(!board[j]){board[j]=1;left--;byJ[i]++;}
     }
   }
   let y=board.slice(); for(let d=R;d>=0;d--){let z=new Uint8Array(d?P[d-1]:0);for(let j=0;j<P[d];j++)if(y[j]===3||d===R&&y[j]===1){nodes[d]++;if(d)z[j%P[d-1]]++;}y=z;} if(!left)zero++;if(left===P[R])all++;remaining+=left;
 }
 return {H,R,fw,remaining,den:2**H*P[R],zero,all,byJ,nodes};
}
return [[4,4],[8,6],[12,8],[16,8]].map(([H,R])=>audit(H,R));
})();
return replay;
})();
const q=r.map(x=>x.nodes.map((v,i)=>i?v-3*x.nodes[i-1]:v));
if(String(q)!==String([[0,3,3,0,0],[3,16,16,0,16,0,0],
 [79,147,184,0,217,0,0,0,0],[681,1433,1730,0,2140,0,0,0,0]]))throw Error(q);
```
