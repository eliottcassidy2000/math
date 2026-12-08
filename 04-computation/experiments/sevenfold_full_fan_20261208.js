"use strict";
const check=(b,msg)=>{if(!b)throw Error(msg);};
const count=(R,M,s)=>{const n=R.length+s+1,F=(1<<n)-1,mask=(1<<R.length)-1,rows=[...R];for(let i=0;i<n-1;i++){const f=F^((1<<(i+1))-1);if(i<R.length)rows[i]|=(f&~mask);else rows[i]=f;if(M&(1<<i) && i<R.length)rows[i]&=~(1<<(n-1));}rows[n-1]=M;const dp=new Int32Array((F+1)*n);for(let v=0;v<n;v++)dp[(1<<v)*n+v]=1;for(let a=1;a<=F;a++)for(let v=0;v<n;v++){const z=dp[a*n+v];if(!z)continue;let W=rows[v]&~a;while(W){const w=W&-W;W^=w;dp[(a|w)*n+31-Math.clz32(w)]+=z;}}return [...dp.slice(F*n)].reduce((s,x)=>s+x,0);};
const rows=[
  {
    "R": [
      168,
      181,
      185,
      18,
      225,
      136,
      175,
      8
    ],
    "mask": 130,
    "B": 504,
    "h": 1,
    "H": 115,
    "overlap": 114
  },
  {
    "R": [
      110,
      236,
      120,
      112,
      163,
      64,
      16,
      109
    ],
    "mask": 68,
    "B": 504,
    "h": 3,
    "H": 111,
    "overlap": 108
  },
  {
    "R": [
      110,
      64,
      2,
      102,
      79,
      22,
      36
    ],
    "mask": 6,
    "B": 63,
    "h": 5,
    "H": 29,
    "overlap": 24
  },
  {
    "R": [
      56,
      1,
      59,
      2,
      106,
      10,
      47
    ],
    "mask": 10,
    "B": 63,
    "h": 7,
    "H": 29,
    "overlap": 22
  },
  {
    "R": [
      32,
      81,
      99,
      39,
      45,
      2,
      57
    ],
    "mask": 33,
    "B": 126,
    "h": 9,
    "H": 57,
    "overlap": 48
  },
  {
    "R": [
      100,
      45,
      0,
      69,
      47,
      12,
      54
    ],
    "mask": 9,
    "B": 126,
    "h": 11,
    "H": 25,
    "overlap": 14
  },
  {
    "R": [
      86,
      188,
      56,
      225,
      8,
      81,
      150,
      53
    ],
    "mask": 73,
    "B": 2016,
    "h": 13,
    "H": 379,
    "overlap": 366
  }
];
for(let k of [5,6,7]) for(const v of rows) {
 const s=k+Math.log2(126/v.B);check(s>=1 && s%1===0,"spacer number");
 check(count(v.R,v.mask,s)===v.h+126*2**k,"tournament path count");
}
for(let a=4;a<=13;a++){
 const M=2**a,n=2**(a-3),seen=new Set();let j=1,carry=-1;
 for(let x=0;x<n;x++,j=j*7%M){if(j===81%M)carry=x;for(let i=0;i<4;i++)seen.add(j*3**i%M);}
 check(seen.size===M/2 && carry>=0 && (a===4 || carry%4===2),"mixed radix");
}
console.log("21 tournament-board checks and dyadic mixed-radix checks through 8192 passed");
