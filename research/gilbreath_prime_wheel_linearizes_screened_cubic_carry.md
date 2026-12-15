# The prime wheel linearizes a screened cubic cap-three carry

The [screened cubic example](https://github.com/eliottcassidy2000/each-problem/blob/10c19103a52fc1a2eb2c03948e3303d4e967a0bc/gilbreath/prime-window-cap-three-fixed-parity-cubic-carry.md) has all eight centered-screen seed triples (e,u,v) and apex/2=(1−e)u(1−v). For the exact same full screen triangle, **every window of consecutive odd primes beginning above 3 realizes only 010 or 101**. Both happen on consecutive primes. Hence the apex/2 is just u on the prime tape with this signature. The cubic is real for the screened model, but it disappears on these prime realizations. No universal cap-three rule or anchored wall statement follows.

The final centered screen {0,2,4} gives gcd of raw differences 1 and raw range 4 or 5. Subtracting the minimum of the six raw half-gaps leaves every screen unchanged: gcd and range are invariant, and after dividing by the gcd the parity test uses an even number of terms, so the common additive term cancels. The normalized word lies in {0,…,5}^6 with at least one zero. The ten exact masks reduce the bounded search to only twelve words.

| Bits | Passing normalized words | Raw minima mod 3 admitting seven labels above 3 |
| --- | --- | --- |
| 100 | 010314, 030134, 121403, 323041, 414310, 434130 | none |
| 101 | 121401, 323043 | 2, 0 respectively |
| 010 | 121041, 323403 | 2, 0 respectively |
| 011 | 121043, 323401 | none |

For the wheel test, accumulate the six increments 2(a+n_j) modulo 3 from zero, where a is the subtracted minimum. If the seven offsets cover all residue classes for each a modulo 3, any putative prime start makes some label divisible by 3. This rules out 100 and 011 even though they have raw integer lifts. No distribution hypothesis enters. The surviving states are realized on 977–1019 (101) and 6977–7019 (010); below 12,000,000 the scan finds respectively ten and eight matching windows.

## Replay
```js
function cube(N){
const s=new Uint8Array(N),p=[];for(let i=2;i*i<N;i++)if(!s[i])for(let j=i*i;j<N;j+=i)s[j]=1;
for(let i=3;i<N;i+=2)if(!s[i])p.push(i);
const z=p.slice(1).map((v,i)=>(v-p[i])/2);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const screens=[[1,5,10,10],[5,10,21],[10,10],[21]];
function check(i,t,want){
 let a=z[i],l=a,h=a,g=0,b=0;for(let j=0;j<=t;j++){let v=z[i+j];l=Math.min(l,v);h=Math.max(h,v);g=gcd(g,Math.abs(v-a));if((j&t)===j)b^=v;}
 if(!g)return want===1;
 let val=(b&(g&-g))?g:0,mask=0;for(;val<=h-l;val+=2*g){if(val>4)return false;mask|=1<<val;}
 return mask===want;
}
const first={},freq={},raw={};
for(let i=0;i+5<z.length;i++){
 let yes=true;for(let t=2;t<=5&&yes;t++)for(let j=0;j<screens[t-2].length;j++)if(!check(i+j,t,screens[t-2][j])){yes=false;break;}
 if(!yes)continue;
 const v=z.slice(i,i+6),d=v.slice(1).map((x,j)=>Math.abs(x-v[j])),h=d.slice(1).map((x,j)=>Math.abs(x-d[j]));
 const x=[h[1]/2,(h[2]-1)/2,(h[3]-1)/2].join("");
 freq[x]=(freq[x]??0)+1;first[x]??=p.slice(i,i+7);raw[x]??=v;
}
return {N,freq,first,raw};
}
function exhaustive(){
const z=[];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const screens=[[1,5,10,10],[5,10,21],[10,10],[21]];
function check(i,t,want){
 let a=z[i],l=a,h=a,g=0,b=0;for(let j=0;j<=t;j++){let v=z[i+j];l=Math.min(l,v);h=Math.max(h,v);g=gcd(g,Math.abs(v-a));if((j&t)===j)b^=v;}
 if(!g)return want===1;
 let val=(b&(g&-g))?g:0,mask=0;for(;val<=h-l;val+=2*g){if(val>4)return false;mask|=1<<val;}
 return mask===want;
}

const f={},pat={};let matched=0;
function walk(k){
 if(k<6){for(let h=0;h<=5;h++){z[k]=h;walk(k+1);}return;}
 if(Math.min(...z)!==0)return;
 for(let t=2;t<=5;t++)for(let j=0;j<screens[t-2].length;j++)if(!check(j,t,screens[t-2][j]))return;
 matched++;
 const d=z.slice(1).map((x,j)=>Math.abs(x-z[j])),h=d.slice(1).map((x,j)=>Math.abs(x-d[j]));
 const x=[h[1]/2,(h[2]-1)/2,(h[3]-1)/2].join(""); f[x]=(f[x]??0)+1;
 const good={};
 for(let q of [3,5,7]){
  good[q]=[];
  for(let a=0;a<q;a++){const v=[0];for(let n of z)v.push((v.at(-1)+2*(a+n))%q);if(new Set(v).size<q)good[q].push(a);}
 }
 (pat[x]??=[]).push({row:z.slice(),good});
}walk(0);return {matched,f,pat};}

console.log(JSON.stringify(exhaustive(),null,2));
console.log(JSON.stringify(cube(12000000),null,2));
```
