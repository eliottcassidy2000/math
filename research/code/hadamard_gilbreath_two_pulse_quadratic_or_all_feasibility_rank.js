
function subspaces(k,d){let list=[];function rec(B,S){if(B.length===d){list.push({B,S});return}let max=Math.max(...S);for(let x=max+1;x<(1<<k);x++){let C=S.map(y=>x^y);if(C.some(y=>y<x))continue;rec(B.concat(x),S.concat(C))}}rec([],[0]);return list}

function pop(x){let r=0;while(x){x&=x-1;r++}return r}
function solve(k,s){let n=1<<k,all=(1n<<BigInt(n))-1n,inter=all^1n^(1n<<BigInt(n-1)),Z=Array.from({length:n},(_,x)=>{let b=0n;for(let y=x;y<n;y=(y+1)|x)b|=1n<<BigInt(y);return b}),valid=h=>!(h&~(h<<1n)&~(h>>1n)&inter);
let pin=0n;for(let i=0;i<n;i++)if(pop(i)>=k-s)pin|=1n<<BigInt(i);
let ss=subspaces(k,s+1),cache=new Map;
let counts={},examples={},bad=[];
for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){let h=Z[x]^Z[y],f0=h;if(valid(h)){add('2');continue}
let filled=h|(~pin&all);if(((h&pin)&~(filled<<1n)&~(filled>>1n)&inter)){add('inf');continue}
let d=x^y,L=cache.get(d);if(!L){L=ss.filter(({S})=>S.includes(d));cache.set(d,L)}
let pass=false;for(let {S}of L){let newh=h;for(let i of S)newh^=Z[x^i];if(valid(newh)){pass=true;break}}if(pass){add('B-2');continue}
for(let {S}of ss){if(S.includes(d))continue;let a=h,b=h;for(let i of S){a^=Z[x^i];b^=Z[y^i]}if(valid(a)||valid(b)){pass=true;break}}
add(pass?'B':'unknown');
function add(t){let key=(x%2)+''+(y%2)+':'+t;counts[key]=(counts[key]??0)+1;examples[key]??=[x,y];if(t==='unknown')bad.push([x,y])}
}
return {k,s,counts,examples,bad}}
function repair(k,unknown){let n=1<<k,all=(1n<<BigInt(n))-1n,inter=all^1n^(1n<<BigInt(n-1)),Z=Array.from({length:n},(_,x)=>{let b=0n;for(let y=x;y<n;y=(y+1)|x)b|=1n<<BigInt(y);return b}),valid=h=>!(h&~(h<<1n)&~(h>>1n)&inter),ss=subspaces(k,3),cache=new Map;
function flat(x){if(cache.has(x))return cache.get(x);let a=ss.map(({S})=>{let f=0n,h=0n;for(let u of S){let y=x^u;f|=1n<<BigInt(y);h^=Z[y]}return {f,h,S}});cache.set(x,a);return a}
let checks=0,found=[],bad=[],rs=123456;function rnd(n){rs^=rs<<13;rs^=rs>>>17;rs^=rs<<5;return(rs>>>0)%n}
for(let[x,y]of unknown){let A=flat(x).filter(a=>!(a.f>>BigInt(y)&1n)),B=flat(y).filter(a=>!(a.f>>BigInt(x)&1n)),h=Z[x]^Z[y],z=null;
function tryPair(a,b){checks++;let r=a.f&b.f;if(!r)return;let rem=r&(r-1n);if(!rem||(rem&(rem-1n)))return;if(!valid(h^a.h^b.h))return;z={x,y,a:a.S,b:b.S}}
for(let i=0;i<500000&&!z;i++)tryPair(A[rnd(A.length)],B[rnd(B.length)]);
if(!z&&k<=6){outer:for(let a of A)for(let b of B){tryPair(a,b);if(z)break outer}}
if(z)found.push(z);else bad.push([x,y])}
return {k,checks,found:found.length,bad,witnesses:found}}

function predicted(x,y){if(!(x&1)&&!(y&1))return true;if((x&1)&&(y&1))return (x&7)===(y&7);let e=x&1?y:x,o=x&1?x:y;return !!((e^o)&2)&&!((e&7)===6&&(o&7)===1)}
for(let k=3;k<=7;k++){let n=1<<k,all=(1n<<BigInt(n))-1n,inter=all^1n^(1n<<BigInt(n-1)),Z=Array.from({length:n},(_,x)=>{let b=0n;for(let y=x;y<n;y=(y+1)|x)b|=1n<<BigInt(y);return b});let pin=0n;for(let i=0;i<n;i++)if(pop(i)>=k-2)pin|=1n<<BigInt(i);
let fail=0;for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){let h=Z[x]^Z[y],filled=h|(~pin&all);let possible=!((h&pin)&~(filled<<1n)&~(filled>>1n)&inter);if(possible!==predicted(x,y))throw Error('formula');if(!possible)fail++}if(fail!==15*n*n/64)throw Error('count');
let q=solve(k,2),r=repair(k,q.bad),cnt={};for(let [key,v]of Object.entries(q.counts)){let t=key.split(':')[1];cnt[t]=(cnt[t]??0)+v}if(r.bad.length)throw Error('unrepaired');if(cnt['2']!==n*(n-2)/8+(5*3**(k-2)-1)/2)throw Error('recursive weight2 count');console.log({k,counts:cnt,exact10:r.found,checks:r.checks,witness:r.witnesses[0]})}
