import assert from 'node:assert/strict';
const mod=(n,m)=>(n%m+m)%m, b=(n,k)=>k<0||n<k?0:(n===2&&k===1?2:1);
function link(n0,n1,d0,d1){if(!n1)return 0;let s=0;for(let a=0;a<=n0;a++)for(let j=0;j<n1;j++)for(let r=1;r<3;r++)if(a+3*j+r===d0+3*d1)s+=b(n0,a)*b(n1-1,j)*n1;return s;}
function mod9(n,d){let ns=n.toString(3).split('').reverse().map(Number),ds=d.toString(3).split('').reverse().map(Number);
 let prevP=1,P=1,Z=0;for(let i=0;i<Math.max(ns.length,ds.length);i++){
   let k=b(ns[i]||0,ds[i]||0),c=i?link(ns[i-1]||0,ns[i]||0,ds[i-1]||0,ds[i]||0):0;
   [prevP,P,Z]=[P%3,(P*k)%9,(Z*k+c*prevP)%3];
 }return mod(P+3*Z,9);}
let row=[1];
for(let n=0;n<=350;n++){
 for(let d=0;d<=n+2;d++)assert.equal(mod9(n,d),row[d]||0);
 row=Array.from({length:n+2},(_,d)=>mod((row[d]||0)+(row[d-1]||0),9));
}
const img=new Set(Array.from({length:108},(_,n)=>[mod((n**3-n)/6,18),mod((2*n**3+n)/3,18)].join(',')));
let sum=new Set(['0,0']),counts=[];
for(let i=1;i<=4;i++){
  let z=new Set();for(let p of sum){let[a,b]=p.split(',').map(Number);for(let q of img){let[c,d]=q.split(',').map(Number);z.add([mod(a+c,18),mod(b+d,18)].join(','));}}
  sum=z;counts.push(z.size);
}
assert.deepEqual(counts,[81,180,252,324]);
const pow=k=>[10,2,4,8,16,14][mod(k,6)];
let obs=new Map;for(let n=12;n<24;n++){
 let o=[pow((n-1)*(n-2)/2),pow(Math.floor((n-1)**2/4)-1)].join(',');
 if(!obs.has(o))obs.set(o,[]);obs.get(o).push(n%12);
}
assert.equal(obs.size,11);assert.deepEqual([...obs.values()].filter(a=>a.length>1),[[1,2]]);
for(let n=3;n<=7;n++)for(let seed=1;seed<=4;seed++){
 const sign=Array.from({length:n},()=>Array(n).fill(0));let rng=seed;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){rng=(Math.imul(rng,1664525)+1013904223)>>>0;sign[j][i]=-(sign[i][j]=(rng>>>31)?1:-1);}
 const full=(1<<n)-1, paths=new Int32Array(1<<n);let h=0;
 function grow(mask,last,w,ok){
  paths[mask]+=w;
  if(mask===full){h+=ok;return;}
  for(let i=0;i<n;i++)if(!(mask>>i&1))grow(mask|1<<i,i,w*(last<0?1:sign[last][i]),ok*(last<0||sign[last][i]===1));
 }
 grow(0,-1,1,1);
 const cover=Array.from({length:full+1},()=>Array(n+1).fill(0));cover[0][0]=1;
 for(let mask=1;mask<=full;mask++)for(let sub=mask;sub;sub=(sub-1)&mask){
  if(!(sub&(mask&-mask)))continue;
  let cnt=0;for(let v=sub;v;v&=v-1)cnt++;
  if(cnt%2===0)continue;
  for(let k=1;k<=n;k++)cover[mask][k]+=paths[sub]*cover[mask^sub][k-1];
 }
 let exact=0,fact=1;for(let k=1;k<=n;k++){fact*=k;exact+=fact*cover[full][k];}
 assert.equal(exact,h*2**(n-1));
}
console.log('Verified the adjacent ternary digit formula through Pascal row 350, the four Pollock images, and the metagraph clock.');