# Why prime 11 also cuts the cap-nine cycles at depths four and five

The [mandatory-seam method at depth three](https://github.com/eliottcassidy2000/math/blob/4813af6053d1e300f4bc05b2412471d3cd17de6b/research/shannon-gilbreath-cap-nine-prime-eleven-mandatory-seams.md) extends to [the deeper wheel cutoff](https://github.com/eliottcassidy2000/math/blob/de5cb882847ecf71baa32edd420f67dc3e89bf6f/research/littlewood-gilbreath-cap-nine-deeper-wheel-filtration.md) without constructing the wheel through 11. Only the shared residue-zero branch has recurrent SCCs. Each row lists the recurrent sizes, number of mandatory residues, and worst number of consecutive complete laps that the mandatory residues alone can leave clear modulo 11:
```
depth    size: seams / clear laps
3        61:10/1, 61:10/1, 29:14/1, 29:14/1
4        162:2/6
5        66:12/2, 66:12/2, 18:18/2
```
The exceptional depth-four component has just two indispensable visits per lap, at residues 4 and 101. Still, adding 105 to the phase each lap necessarily hits a forbidden multiple of 11 by the seventh complete lap. At depth five, three complete laps suffice in every component. These are certificates of extinction, not exact run length ceilings.

A vertex stores its last d half-gaps and current terminal site mod 105. The depth-(d−1) value on those gaps must have a fixed residue modulo 3. Appending a gap remains legal if the new value retains that residue but differs as an integer. For an internal arc of size g at u, a residue r is skipped precisely when 0<(r−u mod 105)<g. Every residue never skipped by an internal arc must appear in a complete traversal. Checking the eleven starting phases for this mandatory set is enough, even though the actual choices of internal arcs are unrestricted.

```js
const laps=(d,R)=>{
const W=105,mod=x=>(x%W+W)%W,gcd=(a,b)=>b?gcd(b,a%b):a,unit=x=>gcd(mod(x),W)===1,B=10**d,B0=B/10;
const D=a=>{while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];};
const G=new Map();
function seed(u,a,key){if(a.length===d){const k=D(a);if(k%3!==R)return;const edges=[];for(let b=1;b<=9;b++)if(unit(u+b)){const e=D([...a.slice(1),b]);if(e%3===R&&e!==k)edges.push([mod(u+b)*B+(key%B0)*10+b,b]);}G.set(u*B+key,edges);return;}
for(let b=1;b<=9;b++)if(unit(u+b))seed(mod(u+b),[...a,b],key*10+b);}
for(let u=0;u<W;u++)if(unit(u))seed(u,[],0);
let I=new Map(),L=new Map(),stack=[],on=new Set(),c=0,groups=[];
function go(v){I.set(v,c);L.set(v,c++);stack.push(v);on.add(v);for(let [w]of G.get(v)){if(!I.has(w)){go(w);L.set(v,Math.min(L.get(v),L.get(w)));}else if(on.has(w))L.set(v,Math.min(L.get(v),I.get(w)));}if(L.get(v)===I.get(v)){let arr=[],w;do{w=stack.pop();on.delete(w);arr.push(w);}while(w!==v);if(arr.length>1)groups.push(arr);}}
for(let v of G.keys())if(!I.has(v))go(v);
const result=groups.map(a=>{const V=new Set(a),E=a.flatMap(v=>G.get(v).filter(([w])=>V.has(w)).map(([w,d])=>[Math.floor(v/B),d])),seams=[...new Set(a.map(v=>Math.floor(v/B)))].sort((a,b)=>a-b).filter(r=>E.every(([u,d])=>mod(r-u)===0||mod(r-u)>=d));let m=0;
for(let x=0;x<11;x++){let j=0;while(j<12&&!seams.some(r=>(r+x+j*105)%11===0))j++;m=Math.max(m,j);}
return [a.length,E.length,seams,m];});
return {states:G.size,result};
};
for(let d of [3,4,5])for(let R=0;R<3;R++)console.log(d,R,JSON.stringify(laps(d,R)));
```
