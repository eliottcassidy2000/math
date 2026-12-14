# Every cheaper distance-four mark bank has a one- or two-label obstruction

Independent [modular distance-four construction and two-bank defect census](https://github.com/eliottcassidy2000/math/commit/c90774eb994984c63934fae90d5776d180914f0c) and [Cauchy's same sharp budget](https://github.com/eliottcassidy2000/math/commit/ac6186a77ad06fa59ab52f4d58fb64bcf7d866b8). The census admits a shorter local failure certificate: no cheaper candidate needs a cut involving three or more compressed labels. Counting all admissible compressed descriptions (banks and medium vertices remain labeled), the minimum failing shore sizes at defects E=0,2,4,6,10 are:

- E=0: 1 singleton failure.
- E=2: no candidates.
- E=4: 3 singleton failures.
- E=6: 4 singleton failures, 1 two-label failure.
- E=10: 2059 singleton failures, 48 two-label failures.

Each row counts the *smallest* certificate in that candidate, measuring the smaller shore after quotienting, not the number of original matrix sites. The failure condition is width below two for any cut (a degree-two vertex rules out an original bridge), or width below four on an even-parity shore. Thus checking the compressed degrees and the compressed pairs is enough at the exact budget edge. This is stronger than saying that a full cut search on at most twelve labels suffices.

```js
function feasible(E){
let count=0,pass=[],hist={};
for(let u=0;u<=E;u++)for(let v=0;u+v<=E;v++)for(let s1=0;u+v+2*s1<=E;s1++)for(let s2=0;u+v+2*(s1+s2)<=E;s2++)for(let c=0;u+v+2*(s1+s2+c)<=E;c++){
const t=2*(u+v)+s1+s2+c-E/2;if(t<0||t>Math.min(u*v,3*u,3*v))continue;
const a1=3*v-t,a2=3*u-t;if((a1+c-s1)%2||(a2+c-s2)%2)continue;
const z1=((u+v+s1-s2)/2)&1,z2=((u+v+s2-s1)/2)&1;
if((u+v+s1-s2)%2)continue;
const es=[], d1=Array(u).fill(0),d2=Array(v).fill(0);
function test(){count++;const es2=[...es];for(let i=0;i<c;i++)es2.push([0,1]);for(let i=0;i<u;i++)for(let z=d1[i];z<3;z++)es2.push([1,2+i]);for(let j=0;j<v;j++)for(let z=d2[j];z<3;z++)es2.push([0,2+u+j]);
const k=2+u+v; let best=99; for(let mask=1;mask<(1<<(k-1));mask++){let parity=((mask&1)?z1:0)+((mask&2)?z2:0);for(let i=2;i<k;i++)parity+=(mask>>i)&1;let b=0;for(const [i,j] of es2)b+=((mask>>i)^(mask>>j))&1;if(b<2||(!(parity&1)&&b<4)){let w=mask.toString(2).split('1').length-1;best=Math.min(best,w,k-w);}}
if(best===99)pass.push([u,v,s1,s2,c,t,[...es]]);else hist[best]=(hist[best]??0)+1;
}
function go(pos,left){if(left===0){test();return;}if(u*v-pos<left)return;const i=Math.floor(pos/v),j=pos%v;if(d1[i]<3&&d2[j]<3){d1[i]++;d2[j]++;es.push([2+i,2+u+j]);go(pos+1,left-1);es.pop();d1[i]--;d2[j]--;}go(pos+1,left);}
go(0,t);
}
return [E,count,pass.slice(0,30),pass.length,hist];
}
const out=[0,2,4,6,10].map(feasible);
if(out.some(x=>x[3]||Object.keys(x[4]).some(k=>+k>2)))throw Error('not local');
console.log(out.map(x=>[x[0],x[4]]));
```
