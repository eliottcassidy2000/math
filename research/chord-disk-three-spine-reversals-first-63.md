# On the chord boards, 27 costs exactly three spine reversals

The [one-spine-reversal census](https://github.com/eliottcassidy2000/math/blob/b74d6eb3a7b972b7f4fc7a9dd58d01070c4478ee/research/chord-disk-one-spine-reversal-first-127.md) first misses 27. Two reversals still cannot make 27 **at any radius**, but three suffice on the straight radius-three chord and realize every expected odd count through 63 using only radii 2,3,4. No geometry cells or apex incidences are changed.

For example use straight word 010101 and reverse spine pairs (2,4), (2,5), (2,6), in one-based full-spine positions. It gives 27 Hamiltonian paths. At two reversals the general insertion bound H≥2^max(0,2R−4−2) excludes R≥6 for H≤63. Exhaustive subset path counts at R=2,3,4,5 use respectively 22,242,1628,13468 marked orientations (with zero, one or two edits); none gives 27. For three edits, the union through 63 from R=2,3,4 is exactly all positive odd counts except 7 and 21. This is a coverage certificate for a restricted family, not all odd counts and not a proof of the Chan–Pak conjecture.

The replay uses integer-exact arithmetic in IEEE doubles: for the largest board enumerated there are 11 vertices, so all intermediate counts are at most 11! and remain below 2^53. Board rows are enumerated between the chord lower bound and disk upper bound, decreasing as required. A reversed pair toggles both ordered adjacency entries, so all orientations are legal tournaments, with no repeated indices within a pair or across the marked edit set.

```js
function go(R,K=2){const boards=[];function add(rs){const i=rs.length+1;if(i>R){let w='',z=0;for(const r of rs){while(z<R-r){w+='0';z++}w+='1'}boards.push(w);return}for(let r=R-i;r<=Math.min(rs.at(-1)??R,Math.floor(Math.sqrt(R*R-i*i)));r++)add([...rs,r]);}add([]);
let all=[],witness=[];for(const w of boards){const n=w.length,N=n+1,full=(1<<N)-1,base=Array(N).fill(0),E=[];for(let i=0;i<n;i++){base[i]=((1<<n)-1)^((1<<(i+1))-1);if(w[i]==='0')base[i]|=1<<n;else base[n]|=1<<i;for(let j=i+1;j<n;j++)E.push([i,j]);}const d=new Float64Array((full+1)*N);function ct(ed){const a=base.slice();for(const [i,j] of ed){a[i]^=1<<j;a[j]^=1<<i;}d.fill(0);for(let x=0;x<N;x++)d[(1<<x)*N+x]=1;for(let s=1;s<full;s++)for(let q=s;q;q&=q-1){let i=31-Math.clz32(q&-q),c=d[s*N+i];if(c)for(let m=a[i]&~s;m;m&=m-1){let b=m&-m,x=31-Math.clz32(b);d[(s|b)*N+x]+=c;}}return d.slice(-N).reduce((a,b)=>a+b,0);}
function test(ed){let h=ct(ed);all.push(h);if(h===27)witness.push([w,ed.map(a=>a.map(x=>x+1))]);}
test([]);for(let i=0;i<E.length;i++){test([E[i]]);if(K>1)for(let j=i+1;j<E.length;j++){test([E[i],E[j]]);if(K>2)for(let k=j+1;k<E.length;k++)test([E[i],E[j],E[k]]);}}}
return {R,num:all.length,small:[...new Set(all.filter(v=>v<=63))].sort((a,b)=>a-b),witness};}
for(const r of [2,3,4,5])if(go(r,2).witness.length)throw Error("27 with two edits");
const a=new Set([2,3,4].flatMap(r=>go(r,3).small));
const want=Array.from({length:32},(_,i)=>2*i+1).filter(n=>n!==7&&n!==21);
if([...a].sort((x,y)=>x-y).join()!==want.join())throw Error("spectrum");
if(!go(3,3).witness.some(([w,e])=>w==="010101"&&JSON.stringify(e)==="[[2,4],[2,5],[2,6]]"))throw Error("marked example");
```
