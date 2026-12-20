# Exact near-top cycle cutoffs at attained caps 14 and 17

Following [Neményi's caps 5, 8 and 11 census](https://github.com/eliottcassidy2000/math/blob/93fa0bbb3e8207d97c6704189f3de06181d99e1b/research/nemenyi-gilbreath-cycle-wheel-exact-depth-and-actual-prime-census.md), the next two attained caps have these exact all-prime-admissible cutoffs:

| Half-gap cap H | Last depth at height H−2 | Phase-marked witnesses at that depth | Best smaller endpoint distance at that depth | Ordinary span of recorded witness |
|---:|---:|---:|---:|---:|
| 14 | 101 | 4 | 1 | 1850 |
| 17 | 87 | 2 | 3 | 1506 |

In particular the last admissible depth **falls** as the attained cap rises from 14 to 17. These are necessary prime-position tests and attaining offset templates, not consecutive-prime realizations. Neményi's independent actual scan through 200 million finds depths 11 and 7 respectively.

## Certificate

The [mod-three cycle classification](https://github.com/eliottcassidy2000/math/blob/3a33d3f41895cab2fd0fbd53559d8b8e3b4ebb2b/research/lagrange-gilbreath-near-top-cycle-walk-mod-three.md) reduces every candidate to a cycle walk on 1,...,H; an odd number of named seam bits on the Lucas stencil is required. The wheel state is the current gap together with its left prime phase modulo W in half-gap coordinates. Both ends must be units. The next gap is an adjacent cycle vertex and reads the same transported phase.

First compute the longest suffix from each valid state, aborting if the wheel graph is cyclic. Then traverse paths from longest potential suffix to shortest. As each site enters, keep the count of used residues at each extra small prime, and cut the branch once a prime is exhausted; adding more offsets cannot restore a missed residue. The suffix length gives a separate bound on how far any path can extend. Check equal-length candidates too so the smaller endpoint score and phase count at the final depth are exact. The remaining primes need checking only on candidates that survive the Lucas test and can match or beat the incumbent depth. Primes beyond the number of sites cannot exclude the tuple.

The two witnesses below were also checked by direct absolute differencing and by enumerating residue classes of their ordinary offsets at all primes through the site count. Counts are of oriented paths with a phase on the displayed wheel, not unique prime patterns. All four calculations below agree on the appropriate phase-marked count even when changing wheels.

```
H=14: 13,14,1,14,13,12,11,12,13,14,1,14,1,14,13,14,13,12,11,12,13,14,13,12,11,10,9,8,7,6,5,4,3,2,1,2,1,14,1,2,3,4,5,6,7,8,9,10,11,12,13,14,13,14,1,14,13,12,11,10,9,8,7,6,5,4,5,6,7,8,9,10,11,12,13,12,11,10,9,8,7,8,7,8,9,10,11,12,13,14,1,2,1,14,1,14,13,14,13,12,11,10
H=17: 3,4,5,6,7,8,9,10,11,12,13,14,13,14,13,12,11,10,9,8,7,6,5,4,5,6,7,8,9,10,11,10,9,8,7,8,7,6,5,4,5,6,7,8,9,10,11,12,13,12,11,10,9,8,7,8,7,8,9,10,11,12,13,14,15,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,17,1,2,3,4,5,6
```

## Replay

```js
function exact(H,W,P){
 const N=H*W,gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a},prime=x=>{if(x<2)return false;for(let y=2;y*y<=x;y++)if(x%y===0)return false;return true};
 const good=Uint8Array.from({length:W},(_,a)=>+(gcd(a,W)===1)), e=new Int32Array(2*N).fill(-1), st=[], G=new Uint8Array(N),tail=new Uint16Array(N);
 const id=(g,a)=>(g-1)*W+a;
 for(let g=1;g<=H;g++)for(let a=0;a<W;a++)if(good[a]&&good[(a+g)%W]){const x=id(g,a);st.push(x);G[x]=g;}
 for(const x of st){const g=G[x],a=(x%W+g)%W;for(let j=0;j<2;j++){const h=j?(g<H?g+1:1):(g>1?g-1:H);if(good[(a+h)%W])e[2*x+j]=id(h,a);}}
 function depth(x){if(tail[x]===65535)throw Error('wheel cyclic'); if(tail[x])return tail[x];tail[x]=65535;let n=1;for(let j=0;j<2;j++){const y=e[2*x+j];if(y>=0)n=Math.max(n,1+depth(y));}return tail[x]=n;}
 for(const x of st)depth(x);
 st.sort((a,b)=>tail[b]-tail[a]);
 const p=Array.from({length:P-2},(_,i)=>i+3).filter(x=>x%2&&W%x&&prime(x));
 const q=Array.from({length:tail[st[0]]},(_,i)=>i+3).filter(x=>x>P&&x%2&&W%x&&prime(x));
 const seen=p.map(z=>new Uint16Array(z));const card=new Uint16Array(p.length).fill(1);
 for(const v of seen)v[0]=1;
 let best=0,ct=0,score=-1,wit,states=0,fullchecks=0,offset=[0],gaps=[],mark=[];
 function suffix(x,y){
  if(gaps.length+tail[x]<best+1)return;
  states++;const g=G[x],z=y+g;
  let k=0;
  for(;k<p.length;k++){let x=z%p[k];if(!seen[k][x]++)card[k]++;if(card[k]===p[k]){k++;break;}}
  const bad=k>0&&card[k-1]===p[k-1];
  if(!bad){
   mark.push(+(gaps.length>0&&Math.abs(g-gaps.at(-1))===H-1));gaps.push(g);offset.push(z);
   const d=gaps.length-1;
   if(d>=2&&d>=best){let s=0;for(let i=d-1;;i=(i-1)&(d-1)){s^=mark[i+1];if(!i)break;}
    if(s){fullchecks++;let yes=true;for(const p of q){if(p>offset.length)break;const m=new Set(offset.map(z=>z%p));if(m.size===p){yes=false;break;}}
      if(yes){if(d>best){best=d;ct=0;score=-1;}
       ct++;const mm=Math.min(gaps[0],H-gaps[0],g,H-g);if(mm>score){score=mm;wit=gaps.slice();}
      }}
   }
   for(let j=0;j<2;j++){const y=e[2*x+j];if(y>=0)suffix(y,z);}
   mark.pop();gaps.pop();offset.pop();
  }
  while(k>0){k--;if(!--seen[k][z%p[k]])card[k]--;}
 }
 for(const x of st){if(tail[x]<best+1)break;suffix(x,0);}
 return {H,W,P,best,ct,score,wit,states,fullchecks};
}
for(const [H,W,P,d,ct,score] of [
 [14,255255,89,101,4,1], [14,15015,61,101,4,1],
 [17,15015,61,87,2,3], [17,255255,79,87,2,3]
]){
 const r=exact(H,W,P);
 if(r.best!==d||r.ct!==ct||r.score!==score)throw Error(JSON.stringify(r));
 let a=r.wit.slice(),s=[0];for(let v of a)s.push(s.at(-1)+2*v);
 while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 if(a[0]!==H-2)throw Error("apex");
 for(let p=2;p<=s.length;p++){
   let is=true;for(let j=2;j*j<=p;j++)if(!(p%j))is=false;
   if(is&&new Set(s.map(x=>x%p)).size===p)throw Error(p);
 }
}
```

This extends the [terminal-defect comparison](https://github.com/eliottcassidy2000/math/blob/cddf09d32e77b27ce5c19ff39786e229b4c719a7/research/cauchy-gilbreath-terminal-defect-next-to-top-wheel.md), which handled a different cap class and one specified family, and the [finite-cycle score](https://github.com/eliottcassidy2000/math/blob/dbdf83ed9fbaa2999d24c070780a93f169e3f6dd/research/hadamard-gilbreath-near-top-finite-cycle-and-actual-prime-witness.md), which handles endpoint geometry before all wheels are imposed.
