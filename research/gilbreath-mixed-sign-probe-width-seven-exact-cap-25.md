# Exact fixed alternating probe cap 25 at Gilbreath width seven

At width seven and initial heights 0–3, distinguish every exact two-boundary state from the right-wall trace through time 12 (including its initial value). Among fixed drives whose first six positive probes are odd, even, odd, even, odd, even, the minimum possible maximum probe is **25**. One optimal drive is **(21,10,13,10,25,14)**. It distinguishes all **8,384** boundary states. An exact search in increasing cap rejected every lower-cap tape; it reached the first success after 3,433,303 tested drives. This extends the [width-five and width-six census](https://github.com/eliottcassidy2000/math/blob/734f575ddda63283e64bfc0cab03b2f995f503c0/research/weil-gilbreath-mixed-sign-probe-caps-width-five-six.md). The comparison signs are allowed to vary; this is not a statement about adaptive drives, longer horizons, or primes.

## Rotate the driven triangle to scan one edge

Write V(t,j) for the strip state at time t and position j=0,…,k−1; a probe x_t enters from the left. The update is V(t+1,0)=|x_t−V(t,0)| and V(t+1,j)=|V(t,j−1)−V(t,j)|. The old right edge gives the first k outputs, at times 0 through k−1. Set Q(r,j)=V(r+j+1,j). Its initial row Q(−1,j)=V(j,j) is exactly the old difference triangle's left edge. One new probe updates that row left-to-right:

    b = x_r
    for j=0,…,k−1: b = |b−Q(r−1,j)|; Q(r,j)=b.

The value Q(r,k−1) is the right-wall output at time k+r. This avoids recomputing untouched cells and shows that the first six probes are the only ones that matter at width seven. For two initial states sharing the right edge, the search checks the six newly touched outputs and stops a pair comparison at the first disagreement. The [all-input boundary equivalence](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md) permits one representative per edge pair.

## Exact replay

A saved collision rejects a drive only if it actually collides for that drive. Any survivor is tested against every boundary state. Reordering the saved collisions changes only the time spent. Height never exceeds the larger of the initial and probe caps; the integer output encodings here are exact within JavaScript's safe integer range. The width-six check is an independent cross-check of the rotated computation.

```js


function find(k,H,p,capMax){
 const a=[],right=[];
 const ids=new Map(),rg=new Map();
 const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 for(let i=0;i<(H+1)**k;i++){
 let s=Array.from({length:k},(_,j)=>Math.floor(i/(H+1)**j)%(H+1)),q=s,L=[],R=[];
 while(q.length){L.push(q[0]);R.push(q.at(-1));q=diff(q);}
 let u=R.join(),v=L.join();if(!rg.has(u))rg.set(u,rg.size);const rr=rg.get(u);
 // Only one representative per exact two-boundary state.
 if(ids.has(u+"/"+v))continue;ids.set(u+"/"+v,ids.size);a.push(L);right.push(rr);
 }
 let w=[],tests=0,x=new Uint16Array(k-1),bm=capMax+1,mem=new Int32Array(k);
 function run(i){mem.set(a[i]);let o=0;
 for(let t=0;t<k-1;t++){
  let b=x[t];
  for(let j=0;j<k;j++){b=Math.abs(b-mem[j]);mem[j]=b;}
  o=bm*o+b;
 }return o; }
 const other=new Int32Array(k);
 function collides(i,j){mem.set(a[i]);other.set(a[j]);
 for(let t=0;t<k-1;t++){let b=x[t],c=b;
 for(let u=0;u<k;u++){b=Math.abs(b-mem[u]);mem[u]=b;c=Math.abs(c-other[u]);other[u]=c;}
 if(b!==c)return false;}return true; }
 const B=bm**(k-1);
 function ok(){tests++;for(let z=0;z<w.length;z++){const [i,j]=w[z];if(collides(i,j)){if(z>0){let h=z>>1;[w[h],w[z]]=[w[z],w[h]];}return false;}}
  let seen=new Map();for(let i=0;i<a.length;i++){const q=B*right[i]+run(i);if(seen.has(q)){w.push([i,seen.get(q)]);return false;}seen.set(q,i);}return true;
 }
 for(let c=1;c<=capMax;c++){
  function go(j,top){if(j===k-1)return top&&ok();for(let y=p<0?1:((p>>j)&1)?1:2;y<=c;y+=p<0?1:2){x[j]=y;if(go(j+1,top||y===c))return true;}return false;}
  if(go(0,false))return {k,H,p,c,x:Array.from(x),tests,witnesses:w.length,classes:a.length}
 }
 return {k,H,p,excluded:capMax,tests,witnesses:w.length,classes:a.length};
}

for(const [k,C,want,tests] of [[6,19,19,78353],[7,31,25,3433303]]){
 const z=find(k,3,21,C);
 if(z.c!==want||z.tests!==tests)throw Error(JSON.stringify(z));
 if(k===7&&(z.classes!==8384||z.x.join()!=="21,10,13,10,25,14"))throw Error(JSON.stringify(z));
 console.log(z);
}
```

This is a synthetic observation theorem; selecting a useful common input is distinct from proving that consecutive prime gaps supply one.
