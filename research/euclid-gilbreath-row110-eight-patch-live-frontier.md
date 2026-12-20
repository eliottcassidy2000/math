# Live-frontier eight-gap certificate for the exact row-110 seed

The [earlier eight-gap certificate](https://github.com/eliottcassidy2000/math/blob/8dfdefddf0469dee59c2f18abdbb9113223ab3b1/research/euclid-gilbreath-row110-adaptive-eight-gap-erasure.md) separated whole dependency cones until the preceding patch died. This pass only protects each live patch from rightward interactions. It coarsens **80,872 exact raw magnitudes** into their independent two-value standard bands with parity on the same 262,144-gap prefix. The earlier wall, full row 110, and full binary row 112 are unchanged. This is not a larger bank than Gauss's separate joint-box construction.

The [pinned mask](https://github.com/eliottcassidy2000/math/blob/2d6fc335a9b2389b24cbea308d603a880c874323/research/data/euclid-row110-eight-patch-mask.json) contains 10,109 triples [start, lifetime, fence]. At each row d, take the largest index j at which any branch of the patch differs from the reference. Its rightward interaction fence for raw starts is j+d+2: a later start at k'≥j+d+2 can have no change to the left of k'−d≥j+2 at row d. Thus no pair of neighboring parents combines the two effects. The first fence is enforced even for d=0, and the global fence is their maximum. Extinct patch branches disappear from the replay. A later patch starts at or past this fence, making all isolated replays composable.

## Checker consuming only the lower representatives and the mask

At measured sites pass the exact height; at the 80,872 coarsened sites pass the lower endpoint of its known band. The higher endpoint is always lower+2. Recompute the fence and lifetime for each mask block from that input, never using its actual hidden endpoints. The shared row and wall follow by the fence argument.

```js
function verify(base, patches){
 const N=base.length,K=8,D=110;
 const R=[base];for(let d=1;d<=112;d++){const z=R.at(-1);R.push(Uint8Array.from({length:z.length-1},(_,i)=>Math.abs(z[i+1]-z[i])))}
 if(R.some(v=>v[0]>1)||R[110].some((v,i)=>v>((i&1)?1:2))||R[112].some(v=>v>1))throw Error("canonical seed/wall");
 let barrier=0,ct=0;
 for(const [k,dStop,saved] of patches){
  if(k<barrier || k+K>N || dStop>D)throw Error("overlap");
  let Q=[],fence=k+K+1,life=0;
  for(let m=1;m<256;m++)Q.push(Uint8Array.from({length:K},(_,i)=>base[k+i]+2*((m>>i)&1)));
  for(let d=1;d<=dStop;d++){
   let l=Math.max(0,k-d),r=Math.min(k+K-1,N-d-1),oldl=Math.max(0,k-d+1),oldr=Math.min(k+K-1,N-d);
   let V=[],H=new Set(),last=-1;
   for(const a of Q){
    let v=new Uint8Array(r-l+1),diff=false;
    for(let j=l;j<=r;j++){
     let u=j<oldl?R[d-1][j]:a[j-oldl],b=j+1>oldr?R[d-1][j+1]:a[j+1-oldl],c=Math.abs(b-u);
     if(j===0&&c>1)throw Error("wall");
     v[j-l]=c;if(c!==R[d][j]){diff=true;last=Math.max(last,j);}
    }
    if(diff){let key=String.fromCharCode(...v);if(!H.has(key)){H.add(key);V.push(v);}}
   }
   if(!V.length){life=d;break;}
   fence=Math.max(fence,d+last+2);Q=V;
  }
  if(life!==dStop||fence!==saved)throw Error([k,life,dStop,fence,saved]);barrier=fence;ct++;
 }
 return {patches:ct,unread:8*ct,seedLength:R[110].length,binaryLength:R[112].length};
}
```

The reference seed is fully binary at row 112. The certificate does not require that every other set of coarsened sites pass, or that the mask can be found from only those readings.
