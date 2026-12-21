# Exact absolute guards at the three-gap span-129 edge

Use the older edge at prime 20,831,299, positive three half-gaps of total at most 129, and baseline wheel {3,5,7}. After reading width w, demand safety against **every** unread binary suffix (including empty), as in [the exact 17-state suffix model](https://github.com/eliottcassidy2000/abstract-structures/blob/da71747c9d8e59dc0345289e41875fbc537c1209/concepts/marked-path-jet-comparison/gilbreath-three-gap-195-exact-guard-trade.md). The known actual old-edge binary suffix from depth 161 is an inherited premise, not re-proved here. No inverse-skip bound is used.

For each width 161–236, enumerate all triples and contract each failure to its set of absolute composite endpoints. A bank of absolute exclusions must hit each such set. Dominated sets can be dropped. Minimum sizes across widths where the required number changes:
```
width    161 163 168 170 171 173 174 178 180 186 218
guards    11  10   9   8   7   6   5   4   3   2   0
```
Every width has identical optimal banks with a cap or with exact span equality. Notably there is **no one-guard regime**. At width 217 the pinned triples (2,3,124) and (6,3,120) have disjoint composite endpoint sets; both fail the suffix test. This proves that at least two absolute sites are needed at any smaller width in the tested range as well, since the safety set is invariant under each binary update. Both tapes are safe without extra guards at width 218.

At width 186 the only optimal absolute bank is {20,831,303, 20,831,311}. At width 185 three pinned failures already have disjoint composite sets: cumulative offsets (2,9,129), (5,126,129), and (6,15,129). So 186 is sharp with two absolute exclusions. The two optimal sites factor as 827 × 25,189 and 2,447 × 8,513; choosing one factor from each gives four two-prime global banks at the same width. These guards are model inputs, not observed extra prime endpoints. Compare [the analogous absolute-site quotient in the eight-gap startup](https://github.com/eliottcassidy2000/math/blob/f8190270b757181a8fa5a8a5eb8622f37e0286eb/research/cauchy-gilbreath-eight-span-thirty-absolute-composite-guards.md): ordinary residue guards pool different absolute values while absolute guards pool different ranks of one value. Neither yields an infinite renewal bound.

## Standalone replay

```js
const p=20831299,seq=[];
function prime(x){
 if(x<2||x%2===0)return x===2;
 for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;
 return true;
}
for(let x=p-7000;x<=p+270;x++)if(prime(x))seq.push(x);
const j=seq.indexOf(p),e=[];
for(let i=1;i<=j;i++){
 let h=(seq[i]-seq[i-1])/2;
 for(let k=0;k<e.length;k++){const a=e[k];e[k]=h;h=Math.abs(a-h);}
 e.push(h);
}
const S=(seq[j+3]-p)/2;

const f=(x,y,z,b)=>[Math.abs(x-b),Math.abs(y-x),Math.abs(z-y)];
const key=(x,y,z)=>(x*128+y)*128+z, out=(x,y,z)=>Math.max(x,Math.abs(x-y),Math.abs(Math.abs(x-y)-Math.abs(y-z)));
let A=[];for(let x=0;x<=1;x++)for(let y=0;y<=2;y++)for(let z=0;z<=4;z++)if(out(x,y,z)<=1)A.push([x,y,z]);for(;;){const B=A.filter(t=>[0,1].every(b=>A.some(u=>u.join()===f(...t,b).join())));if(A.length===B.length)break;A=B;}
const OK=new Uint8Array(25000);for(const t of A)OK[key(...t)]=1;

const D=Array.from({length:S+1},(_,i)=>{let n=p+2*i,A=[];for(let q=3;q*q<=n;q+=2){if(n%q!==0)continue;A.push(q);while(n%q===0)n/=q;}if(n>1&&n!==p+2*i)A.push(n);return A;});
const pool=[[],[]], keyR=(q,j)=>q+":"+j;
function solve(H){
 const idx=[...new Set(H.flat())].sort((a,b)=>a-b),M=H.map(e=>e.reduce((s,x)=>s|(1n<<BigInt(idx.indexOf(x))),0n)), memo=new Map;
 function min(L){if(!L.length)return 0;const k=L.join(",");if(memo.has(k))return memo.get(k);let u=L[0],best=Infinity;while(u){const b=u&-u;u-=b;best=Math.min(best,1+min(L.filter(h=>!(h&b))));}memo.set(k,best);return best;}
 const answers=new Set;function recover(L,s){if(!L.length){answers.add(s);return;}let u=L[0],v=min(L);while(u){const b=u&-u;u-=b;let R=L.filter(h=>!(h&b));if(min(R)===v-1)recover(R,s|b);}}
 let v=min(M);recover(M,0n);return [v,[...answers].map(s=>idx.filter((_,i)=>s&(1n<<BigInt(i))))];}
const W=Array.from({length:76},(_,i)=>161+i), B=W.map(()=>[[],[]]);
for(let a=1;a<=S-2;a++)for(let b=1;b<=S-a-1;b++)for(let c=1;c<=S-a-b;c++){
 const es=[a,a+b,a+b+c];if(es.some(i=>D[i].some(q=>[3,5,7].includes(q))))continue;
 let x=a,y=b,z=c,abs=es.filter(i=>D[i].length).map(i=>p+2*i),pin=a+b+c===S;
 for(let i=0;i<=236;i++){if(i>=161&&!OK[key(x,y,z)]){B[i-161][0].push({abs,es});if(pin)B[i-161][1].push({abs,es})}if(i===236)break;
 [x,y,z]=f(x,y,z,e[i]);}
}
function stat(b){if(b.some(z=>!z.abs.length))return [b.length,null];let E=b.map(z=>z.abs).sort((x,y)=>x.length-y.length),M=[];for(let x of E)if(!M.some(y=>y.every(u=>x.includes(u))))M.push(x);const [m,A]=solve(M);return [b.length,m,A.length,M,A]}
let grid=W.map((w,i)=>[w,B[i].map(stat)]);
let front=grid.filter(([w,x],i)=>i===0||x.some((v,j)=>v[1]!==grid[i-1][1][j][1]));

const expected="161:11,163:10,168:9,170:8,171:7,173:6,174:5,178:4,180:3,186:2,218:0";
const invariant=grid.every(([,v])=>JSON.stringify(v[0][4])===JSON.stringify(v[1][4]));
if(!invariant||front.map(([w,v])=>w+":"+v[0][1]).join()!==expected||
  JSON.stringify(grid[186-161][1][0][4])!=="[[20831303,20831311]]")throw Error("frontier");
console.log(expected);
```
