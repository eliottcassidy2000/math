# A better Hoffman–Singleton observer must keep at least seven vertices on each shore

This strengthens the [pentagon-shore wall](https://github.com/eliottcassidy2000/math/blob/8fb6ba04de7ff586eb6851ddcff15303cd5c926e/research/moore-observation-integral-spectrum-and-pentagon-wall_20261215.md). Any balanced remainder with at least 27 sites has at most 20 sites on either shore, hence at least seven on each. This is a restriction on the search region, not an improvement to the unconditional 17–24 observation interval.

## Necessary pair graph

Use the Hoffman–Singleton coordinates P_(a,b), Q_(c,d) over F5. A Q vertex attaches to one P vertex per pentagon, via b=d−ac. Take two Q sites and consider cycles having exactly those two sites on their shore. If they are adjacent, an induced cycle through both uses their edge and one induced connecting path through a P row. The edge would be a chord in a cycle using two P rows. If the Q sites are nonadjacent, a cycle with these sites uses two distinct rows; the occurrences within each row are induced paths in a pentagon between the two attachments. When attachments coincide this route consists of two edges; otherwise its length is two plus the length of an induced arc on the pentagon, so we use each clockwise or counterclockwise arc of length at most three. Routes in distinct rows have no edge between their P vertices. Consequently the named P supports of forbidden induced cycles through the pair can be tabulated without checking any larger cycles.

For any removed set D on the P shore, mark Q pairs adjacent in an auxiliary graph exactly when D intersects all their forbidden supports. Every legal Q selection is a clique here. The exact maximum clique sizes over all D of sizes 0,1,2,3,4 are respectively **1,1,1,2,4**. In particular with at least 21 retained P sites the total is at most 26. The same holds for Q, since the relabeling P_(a,b) ↦ Q_(a,2b), Q_(c,d) ↦ P_(-2c,2d) interchanges shores and preserves adjacency. These are upper bounds on legal completions; the clique screen does not certify that a larger selected Q set has no cycles spanning three or more Q vertices.

## Exact replay

```js
const masks=[];
for(let A=0;A<25;A++)for(let B=A+1;B<25;B++){
 const c=A/5|0,d=A%5,e=B/5|0,f=B%5,paths=[];
 for(let a=0;a<5;a++){
  const x=(d-a*c+25)%5,y=(f-a*e+25)%5,opts=[];
  if(x===y)opts.push([2,1<<(5*a+x)]);
  else for(const step of [1,4]){
   let z=x,k=0,mask=1<<(5*a+x);
   while(z!==y){z=(z+step)%5;k++;mask|=1<<(5*a+z);}
   if(k<=3)opts.push([k+2,mask]);
  }
  paths.push(opts);
 }
 const hits=[];
 if(c===e&&[2,3].includes((f-d+5)%5)){
  for(const [n,S] of paths.flat())if((n+1)%3===0)hits.push(S);
 } else for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)
  for(const [n,S] of paths[i])for(const [m,T] of paths[j])
   if((n+m)%3===0)hits.push(S|T);
 masks.push([A,B,hits]);
}
const maxima=[];
for(let r=0;r<=4;r++){
 let best=1;
 function scan(j,left,mask){
  if(left){for(let a=j;a<=25-left;a++)scan(a+1,left-1,mask|(1<<a));return;}
  const E=new Uint32Array(25);
  for(const [A,B,ss] of masks)if(ss.every(s=>s&mask))E[A]|=1<<B;
  function clique(k,choices){
   best=Math.max(best,k);
   while(choices && k+(choices.toString(2).match(/1/g)?.length??0)>best){
    const b=choices&-choices;choices^=b;
    clique(k+1,choices&E[31-Math.clz32(b)]);
   }
  }
  clique(0,2**25-1);
 }
 scan(0,r,0);maxima.push(best);
}
if(maxima.join()!=="1,1,1,2,4") throw Error(maxima.join());
```

The useful compression is to store each pair's actual forbidden-support bank. Merely assigning a number of live paths to the pair would not allow it to respond to a specific changed P address.
