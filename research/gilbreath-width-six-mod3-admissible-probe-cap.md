# Prime-wheel restrictions shrink the width-six probe budget

The [cap-17 synthetic observer](https://github.com/eliottcassidy2000/math/blob/1ca0a941da0a5eb9af5e5546136ff5066dc85faf/research/gilbreath-width-six-causal-cap17-common-right-cube.md) starts with entries 0 through 3. For actual half-gaps, zero is impossible. If all seven primes are greater than 3, their seven cumulative half-gap residues cannot exhaust all three residues mod 3: a translation of that residue list must avoid zero. Test these two restrictions before building the observer.

| Initial width-six class | Public full right boundary | Causal feedback | Fixed drive |
|---|---:|---:|---:|
| Positive entries at most 3 | 16 | 16 | 17 |
| Same, with mod-3 admissible cumulative residues | 8 | 9 | 9 |

The second class has 127 words: residue walks must remain in {0,1} or {0,2}, starting at 0. Each step has exactly two possible destinations in one prescribed pair, with one corresponding input from {1,2,3}; the two families meet only in the all-3 word. This uses mod 3 on **cumulative prime sites**, not on the local fold heights. It removes the [unique full-right obstruction at cap 16](https://github.com/eliottcassidy2000/math/blob/86297f1df76a8b2345bde1756473433ea23780e7/research/gilbreath-width-six-unique-common-right-obstruction.md), but further reductions need the whole finite observation test.

The test below retains the same ten-append deadline and the same positive alternating probe parities (odd/even/odd/even/odd). In causal mode available information at the next choice is exactly the right-boundary prefix; in public mode it is known initially. A leaf succeeds iff identical observations imply identical target left boundaries. Every tested cap considers every legal action; the search is monotone in cap so checking the threshold and its immediate predecessor would also suffice. The probes themselves are synthetic and are **not** required to extend the original prime pattern. The restricted observer says nothing about a finite cap for actual consecutive prime gaps or about Gilbreath's leading-one conjecture.

```js



function instance(k,H,mode0){
 const bins=[];let ids=0;for(let num=0;num<(H+1)**k;num++){let m=num,s=[];for(let j=0;j<k;j++){s.push(m%(H+1));m=Math.floor(m/(H+1));}if(mode0){if(s.includes(0))continue;if(mode0===2){let a=0,U=1;for(const z of s){a=(a+z)%3; U|=1<<a;}if(U===7)continue;}}let q=s,L=[],R=[];while(q.length){L.push(q[0]);R.push(q.at(-1));q=q.slice(1).map((v,i)=>Math.abs(v-q[i]));}bins.push({s,L:L.join(),R,id:ids++});}
 function split(list,n){const t=new Map();for(const u of list){const q=u.R.slice(0,n).join();if(!t.has(q))t.set(q,[]);t.get(q).push(u);}return [...t.values()];}
 function run(s,x){let c=s.slice(),o=[];for(let t=0;t<2*k-2;t++){for(let j=k-1;j>0;j--)c[j]=Math.abs(c[j-1]-c[j]);c[0]=Math.abs((x[t]??1)-c[0]);if(t>=k-1)o.push(c[k-1]);}return o.join();}
 function solved(list,x){const seen=new Map();for(const {s,L,R} of list){const z=R.join()+"/"+run(s,x);if(seen.has(z)&&seen.get(z)!==L)return false;seen.set(z,L);}return true;}
 function find(cap,p,mode,detail=false){
  function rec(list,x){const t=x.length;if(t===k-1)return solved(list,x)?true:null;
   for(let y=p<0?1:((p>>t)&1?1:2);y<=cap;y+=p<0?1:2){const tasks=mode==="causal"?split(list,t+2):[list],a=[];let ok=true;
    for(const task of tasks){const v=rec(task,[...x,y]);if(v===null){ok=false;break;}if(detail)a.push([task[0].R.slice(0,t+2).join(),v]);}if(ok)return detail?[y,Object.fromEntries(a)]:true;
   }
   return null;
  }const roots=mode==="public"?split(bins,k):mode==="causal"?split(bins,1):[bins];const out={};for(const r of roots){const a=rec(r,[]);if(a===null)return detail?{fail:r[0].R.slice(0,mode==="public"?k:1),n:r.length}:false;if(detail)out[r[0].R.slice(0,mode==="public"?k:1).join()]=a;}return detail?out:true;
 }
 return {find};
}



for (const [model,wants] of [[1,[16,16,17]],[2,[8,9,9]]]){
 const g=instance(6,3,model);
 for (const [i,mode] of ["public","causal","fixed"].entries()){
  const k=wants[i];
  if(g.find(k-1,21,mode)||!g.find(k,21,mode))throw Error([model,mode,k]);
 }
}
```
