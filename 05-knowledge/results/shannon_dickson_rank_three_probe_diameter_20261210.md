# Thirteen Frobenius directions in a short prime window

This is the rank-three continuation of [Fermat’s width-24 rank-two bank](https://github.com/eliottcassidy2000/math/commit/89ed79b6b02bc984242f4209deffb52e6285292c). Use the cubic cyclotomic characters of conductors 7,13,19: discrete logarithms modulo 3 with primitive roots 3,2,2 respectively. Require primes q>3 with q≡2 mod 3. Each nonzero readout is normalized so its first nonzero coordinate is 1. The thirteen normalized rows constitute the projective plane PG(2,3).

**Result.** Every prime bank reading all 13 directions has diameter at least 144. The bound 144 is attained by an admissible pattern, and is therefore attained infinitely often conditional on Dickson. Unconditionally a bank of diameter 180 exists. The exact unconditional minimum within [144,180] is not asserted.

## Complete local diameter check

Write the starting site as y=5+6x. At width 6J only slots j=0,…,J can occur. The character row depends only on x+j modulo 1729=7·13·19; nonunits and all-zero rows are unusable. For primes all above 13, one must also avoid one slot class mod 5 and one mod 11, namely those making y+6j divisible by the corresponding prime. All pairs of avoided classes are independent of the character anchor by CRT. No further local obstruction exists: 2,3 are taken care of by 5 mod 6; 7,13 and 19 by the character units; for a prime >13 not yet marked, thirteen positions cannot fill all its residue classes.

For each anchor x mod 1729 and each pair of forbidden classes a mod 5, b mod 11, scan the remaining positions j and union their nonzero projective labels. The complete counts are:

| J | anchors with full projective labels before 5,11 | anchor/class triples after 5,11 |
|---:|---:|---:|
| 12–20 | 0 | 0 |
| 21 | 2 | 0 |
| 22 | 6 | 0 |
| 23 | 12 | 0 |
| 24 | 22 | 2 |

If J<12 there are fewer than 13 slots. An actual bank could use the exceptional small probe 5 or 11 (neither 7 nor 13 is a probe). If either occurs, a bank of width <144 starts at 5 or 11 and it suffices to sieve through start+138. Both cases miss the direction 001 (also others). Thus the lower bound applies to every actual prime bank in the stated class.

## Sharp admissible patterns and actual primes

For the first successful anchor the slots are
```
j = 0,3,4,8,9,10,13,16,18,20,21,23,24,
y = 261203 mod 570570.
```
Slot 10 can also be replaced by 15. The second successful anchor has y=119033 mod 570570 and slots 0,1,3,4,6,8,9,11,15,16,20,21,24 (slot 9 can also be replaced by 14). The modulus 570570=6·7·13·19·5·11 preserves all marks. Its prime divisors divide none of the offsets y+6j. Every uncovered prime is >13, so the thirteen forms 570570t+y+6j are admissible. Dickson predicts infinitely many t at diameter 144.

An unconditional width-180 bank, entrywise prime and covering every projective direction, is
```
137,167,173,191,227,233,251,263,269,281,293,311,317.
```
The optional sieve below also finds no smaller bank whose last prime is ≤20,000,000. This bounded calculation is not a global exclusion of 144,150,156,162,168,174.

## Replay (Node)

```js
const a=(()=>{
const p=[7,13,19],gen=[3,2,2],N=7*13*19, mod=(x,m)=>(x%m+m)%m;
const log=p.map((q,i)=>{let a=[],v=1;for(let j=0;j<q-1;j++,v=v*gen[i]%q){if(a[v]!==undefined)throw Error("bad generator");a[v]=j%3;}return a});
const key=x=>{const row=p.map((q,i)=>log[i][mod(x,q)]);if(row.includes(undefined))return 0;const a=row.find(y=>y);if(!a)return 0;let k=row.reduce((k,v)=>3*k+v*a%3,0);return 1<<k};
const ALL=Array.from({length:27},(_,k)=>[Math.floor(k/9),Math.floor(k/3)%3,k%3]).reduce((m,row,i)=>row.find(x=>x)===1?m|1<<i:m,0);
const tbl=Array.from({length:N},(_,x)=>key(5+6*x));let width,certs=[],possible=[];
for(let J=12;J<120;J++){
 let num=0,g=0;
 for(let x=0;x<N;x++){
  let mask=0; for(let j=0;j<=J;j++)mask|=tbl[(x+j)%N];
  if(mask!==ALL)continue;g++;
  for(let a=0;a<5;a++)for(let b=0;b<11;b++){
   let mask=0,sz=0; const slots=[];
   for(let j=0;j<=J;j++)if(j%5!==a&&j%11!==b){let d=tbl[(x+j)%N];if(d&&(mask&d)===0){mask|=d;slots.push(j);}}
   if(mask===ALL){num++;if(certs.length<1e4)certs.push([x,a,b,slots])}
  }
 }
 possible.push([J,g,num]);if(num){width=J*6;break;}
}
return {width,possible,certs};
})();
console.log(a);
if(a.width!==144||a.certs.length!==2)throw Error("residue mismatch");
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d!==0);
const mods=[7,13,19],roots=[3,2,2];
const logs=mods.map((p,i)=>{let v=1,m=[];for(let j=0;j<p-1;j++,v=v*roots[i]%p)m[v]=j%3;return m});
const key=q=>{const r=mods.map((p,i)=>logs[i][q%p]),a=r.find(x=>x);return a&&!r.includes(undefined)?r.map(v=>a*v%3).join(''):''};
for(const y of [5,11]) {
 let keys=new Set(Array.from({length:24},(_,j)=>y+6*j).filter(prime).map(key));
 if(keys.has('001'))throw Error('small-prime exception');
}
```

Optional actual-prime sieve:
```js
console.log((()=>{
const limit=20000000, s=new Uint8Array(limit+1); s[0]=s[1]=1; for(let p=2;p*p<=limit;p++)if(!s[p])for(let q=p*p;q<=limit;q+=p)s[q]=1;
const ps=[7,13,19],gs=[3,2,2],N=7*13*19;
const log=ps.map((q,i)=>{let a=[],v=1;for(let j=0;j<q-1;j++,v=v*gs[i]%q)a[v]=j%3;return a});
function key(x){const row=ps.map((q,i)=>log[i][x%q]);if(row.includes(undefined))return 0;const a=row.find(y=>y);if(!a)return 0;return 1<<row.reduce((k,v)=>3*k+v*a%3,0)}
const tbl=Array.from({length:N},(_,x)=>key(5+6*x));let best=1e6,pair=null,a=[];const prev=new Int32Array(27).fill(-1), ids=[];
for(let j=0;j<27;j++){const d=[Math.floor(j/9),Math.floor(j/3)%3,j%3].find(v=>v);if(d===1)ids.push(j);}
for(let q=5,k=0;q<=limit;q+=6,k=(k+1)%N){if(!s[q]&&tbl[k]){prev[31-Math.clz32(tbl[k])]=q;let start=Infinity;for(const i of ids){if(prev[i]<start)start=prev[i];}if(start>=0&&q-start<best){best=q-start;pair=[start,q];a=ids.map(i=>prev[i]).sort((a,b)=>a-b)}}}
return {limit,best,pair,a};
})());
```
