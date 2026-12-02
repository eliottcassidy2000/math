'use strict';
function count(R){
 const n=R.length,M=1<<n,E=new Int32Array(M*n);
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 let h=0;for(let m=1;m<M;m++)for(let i=0;i<n;i++){const c=E[m*n+i];if(!c)continue;
 if(m===M-1)h+=c;
 for(let f=R[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=c;}
 }return h;
}
function board(n,code){const rows=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,code>>=1)if(code&1)rows[i]|=1<<j;else rows[j]|=1<<i;return rows;}

function profile(R){
 const n=R.length,M=1<<n,E=new Int32Array(M*n),I=new Int32Array(M*n),h=new Int32Array(M);
 h[0]=1;
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=I[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){
  const c=E[m*n+i],d=I[m*n+i];h[m]+=c;
  if(c)for(let f=R[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=c;}
  if(d)for(let f=(M-1)&~(R[i]|m);f;f&=f-1){const j=31-Math.clz32(f&-f);I[(m|1<<j)*n+j]+=d;}
 }
 const L=Array(n).fill(0),O=L.slice(),K=L.slice(),A=Array.from({length:n},()=>L.slice());
 for(let m=0;m<M;m++){
  const s=M-1-m,odd=m.toString(2).replace(/0/g,'').length%2;
  for(let i=0;i<n;i++){
   const c=E[m*n+i];if(!m)K[i]=I[s*n+i];if(!c)continue;
   L[i]+=c*h[s];if(odd)O[i]+=c*h[s];
   if(!s)continue;
   for(let j=0;j<n;j++)A[i][j]+=c*I[s*n+j];
  }
 }
 return q=>{
  let H=0,l=0,o=0;
  for(let i=0;i<n;i++){
   if(q>>i&1){l+=L[i];o+=O[i];H+=E[(M-1)*n+i];for(let j=0;j<n;j++)if(!(q>>j&1))H+=A[i][j];}
   else H+=K[i];
  }
  return [h[M-1],l,H+2*o-l,H,2*o-l];
 };
}

const chk=(x,m)=>{if(!x)throw Error(m);};
function F(u){let ans=0;while(u){const v=u>>1;if(!(u&1))ans+=v+(v&1);u=v;}return ans;}
const P=u=>37+27*u+11*F(u)+(u&1);
const low=[24,1,3,6,14], high=[92,117,24,82,32,13,52];
function pad(R,Q,U){
 const b=U?[...U.toString(2)].map(Number):[], k=b.length,n=k+R.length,A=Array(n+1).fill(0);
 for(let i=0;i<k;i++){
  for(let j=i+1;j<n;j++)A[i]|=1<<j;
  if(b[i])A[n]|=1<<i;else A[i]|=1<<n;
 }
 for(let i=0;i<R.length;i++){
  A[k+i]=R[i]<<k;
  if(Q>>i&1)A[k+i]|=1<<n;else A[n]|=1<<(k+i);
 }
 return A;
}

const bank=[
 [
  {
   "rows": [
    8,
    1,
    3,
    6
   ],
   "q": 4,
   "k": 0,
   "b": 0,
   "sig": [
    5,
    6,
    11,
    1
   ]
  },
  {
   "rows": [
    62,
    20,
    40,
    114,
    4,
    18,
    55
   ],
   "q": 1,
   "k": 0,
   "b": 0,
   "sig": [
    35,
    42,
    77,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    12,
    17,
    2,
    22,
    5
   ],
   "q": 8,
   "k": 0,
   "b": 0,
   "sig": [
    13,
    14,
    27,
    1
   ]
  },
  {
   "rows": [
    12,
    85,
    48,
    6,
    41,
    11,
    61
   ],
   "q": 64,
   "k": 0,
   "b": 0,
   "sig": [
    91,
    98,
    189,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    12,
    17,
    2,
    22,
    5
   ],
   "q": 1,
   "k": 0,
   "b": 0,
   "sig": [
    13,
    15,
    28,
    1
   ]
  },
  {
   "rows": [
    106,
    116,
    17,
    86,
    97,
    76,
    4
   ],
   "q": 1,
   "k": 0,
   "b": 0,
   "sig": [
    91,
    105,
    196,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    12,
    17,
    2,
    22,
    5
   ],
   "q": 2,
   "k": 0,
   "b": 0,
   "sig": [
    13,
    18,
    31,
    1
   ]
  },
  {
   "rows": [
    22,
    108,
    80,
    101,
    74,
    85,
    1
   ],
   "q": 16,
   "k": 0,
   "b": 0,
   "sig": [
    91,
    126,
    217,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    12,
    17,
    2,
    22,
    5
   ],
   "q": 2,
   "k": 0,
   "b": 0,
   "sig": [
    13,
    18,
    29,
    0
   ]
  },
  {
   "rows": [
    8,
    37,
    121,
    50,
    35,
    65,
    27
   ],
   "q": 64,
   "k": 0,
   "b": 0,
   "sig": [
    91,
    126,
    203,
    0
   ]
  }
 ],
 [
  {
   "rows": [
    18,
    12,
    57,
    17,
    2,
    27
   ],
   "q": 32,
   "k": 0,
   "b": 0,
   "sig": [
    19,
    23,
    42,
    1
   ]
  },
  {
   "rows": [
    14,
    68,
    112,
    54,
    35,
    3,
    57
   ],
   "q": 64,
   "k": 0,
   "b": 0,
   "sig": [
    133,
    161,
    294,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    62,
    4,
    40,
    18,
    6,
    26
   ],
   "q": 4,
   "k": 0,
   "b": 0,
   "sig": [
    11,
    26,
    37,
    1
   ]
  },
  {
   "rows": [
    84,
    73,
    58,
    1,
    10,
    91,
    28
   ],
   "q": 16,
   "k": 0,
   "b": 0,
   "sig": [
    77,
    182,
    259,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    50,
    4,
    41,
    51,
    38,
    2
   ],
   "q": 1,
   "k": 0,
   "b": 0,
   "sig": [
    19,
    29,
    48,
    1
   ]
  },
  {
   "rows": [
    108,
    17,
    42,
    66,
    45,
    74,
    22
   ],
   "q": 64,
   "k": 0,
   "b": 0,
   "sig": [
    133,
    203,
    336,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    12,
    17,
    2,
    22,
    5
   ],
   "q": 24,
   "k": 0,
   "b": 0,
   "sig": [
    13,
    32,
    37,
    1
   ]
  },
  {
   "rows": [
    56,
    117,
    65,
    22,
    68,
    92,
    9
   ],
   "q": 34,
   "k": 0,
   "b": 0,
   "sig": [
    91,
    224,
    259,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    18,
    8,
    27,
    17,
    2
   ],
   "q": 11,
   "k": 0,
   "b": 0,
   "sig": [
    5,
    36,
    31,
    1
   ]
  },
  {
   "rows": [
    62,
    20,
    40,
    114,
    4,
    18,
    55
   ],
   "q": 70,
   "k": 0,
   "b": 0,
   "sig": [
    35,
    252,
    217,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    18,
    12,
    57,
    17,
    2,
    27
   ],
   "q": 1,
   "k": 0,
   "b": 0,
   "sig": [
    19,
    52,
    71,
    1
   ]
  },
  {
   "rows": [
    38,
    88,
    66,
    69,
    77,
    30,
    33
   ],
   "q": 2,
   "k": 1,
   "b": 1,
   "sig": [
    133,
    364,
    497,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    0,
    33,
    27,
    19,
    35,
    13
   ],
   "q": 1,
   "k": 0,
   "b": 0,
   "sig": [
    11,
    100,
    111,
    1
   ]
  },
  {
   "rows": [
    88,
    109,
    113,
    100,
    74,
    17,
    32
   ],
   "q": 32,
   "k": 2,
   "b": 3,
   "sig": [
    77,
    700,
    777,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    18,
    52,
    25,
    51,
    0,
    21
   ],
   "q": 17,
   "k": 0,
   "b": 0,
   "sig": [
    13,
    130,
    125,
    1
   ]
  },
  {
   "rows": [
    50,
    96,
    43,
    35,
    14,
    16,
    61
   ],
   "q": 25,
   "k": 1,
   "b": 1,
   "sig": [
    91,
    910,
    875,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    0,
    33,
    27,
    19,
    35,
    13
   ],
   "q": 1,
   "k": 0,
   "b": 0,
   "sig": [
    11,
    100,
    111,
    0
   ]
  },
  {
   "rows": [
    88,
    109,
    113,
    100,
    74,
    17,
    32
   ],
   "q": 32,
   "k": 2,
   "b": 3,
   "sig": [
    77,
    700,
    777,
    0
   ]
  }
 ],
 [
  {
   "rows": [
    18,
    12,
    57,
    17,
    2,
    27
   ],
   "q": 10,
   "k": 1,
   "b": 0,
   "sig": [
    19,
    159,
    79,
    0
   ]
  },
  {
   "rows": [
    40,
    81,
    83,
    54,
    97,
    70,
    9
   ],
   "q": 121,
   "k": 0,
   "b": 0,
   "sig": [
    133,
    1113,
    553,
    0
   ]
  }
 ],
 [
  {
   "rows": [
    4,
    57,
    18,
    53,
    1,
    21
   ],
   "q": 27,
   "k": 0,
   "b": 0,
   "sig": [
    15,
    149,
    76,
    1
   ]
  },
  {
   "rows": [
    38,
    28,
    112,
    21,
    1,
    90,
    27
   ],
   "q": 7,
   "k": 1,
   "b": 0,
   "sig": [
    105,
    1043,
    532,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    0,
    33,
    27,
    19,
    35,
    13
   ],
   "q": 59,
   "k": 0,
   "b": 0,
   "sig": [
    11,
    177,
    72,
    1
   ]
  },
  {
   "rows": [
    26,
    112,
    115,
    102,
    8,
    17,
    49
   ],
   "q": 105,
   "k": 1,
   "b": 0,
   "sig": [
    77,
    1239,
    504,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    44,
    93,
    8,
    0,
    77,
    30,
    45
   ],
   "q": 123,
   "k": 0,
   "b": 0,
   "sig": [
    11,
    289,
    44,
    1
   ]
  },
  {
   "rows": [
    14,
    108,
    104,
    64,
    47,
    73,
    17
   ],
   "q": 86,
   "k": 2,
   "b": 0,
   "sig": [
    77,
    2023,
    308,
    1
   ]
  }
 ],
 [
  {
   "rows": [
    44,
    93,
    8,
    0,
    77,
    30,
    45
   ],
   "q": 123,
   "k": 0,
   "b": 0,
   "sig": [
    11,
    289,
    33,
    0
   ]
  },
  {
   "rows": [
    14,
    108,
    104,
    64,
    47,
    73,
    17
   ],
   "q": 86,
   "k": 2,
   "b": 0,
   "sig": [
    77,
    2023,
    231,
    0
   ]
  }
 ]
];
const FN=(B,k)=>{let a=0;while(k--){a=2*a+(B&1);B>>=1;}return a;};
function evalProfile(t){
 const [h,L,,H,C]=profile(t.rows)(t.q),p=t.sig[3],B=2**t.k;
 const r=t.k ? FN(t.b,t.k):0;
 return t.k?[h,L*B+h*(B-1-r),H+L*t.b+h*F(t.b)+C*(t.b&1)+h*p*Number(t.b<B/2),p]:[h,L,H+C*p,p];
}
for(const [a,b] of bank){
 for(const t of [a,b])chk(evalProfile(t).join()===t.sig.join(),'exact profile of physical table');
 chk(a.sig.slice(0,3).every((v,i)=>b.sig[i]===7*v)&&a.sig[3]===b.sig[3],'exact sevenfold');
 for(let v=a.sig[3];v<8;v+=2){
  for(const t of [a,b]){
   const [h,L,D]=t.sig;
   chk(count(pad(t.rows,t.q,v*2**t.k+t.b))===D+L*v+h*F(v),'independent physical path check');
  }
 }
}
const N=10000000,prime=new Uint8Array(N),hit=new Uint8Array(N),tab=new Int32Array(Math.floor(N/6)+1);
prime.fill(1,2);for(let p=2;p*p<N;p++)if(prime[p])for(let m=p*p;m<N;m+=p)prime[m]=0;
for(let t=1;t<tab.length;t++)tab[t]=tab[t>>1]+(t%2?0:(t>>1)+(t>>1&1));
const profiles=bank.map(x=>x[0].sig).concat([[11,27,37,0],[11,27,38,1]]);
for(const [h,L,d,p] of profiles)for(let v=p;L*v+d<N;v+=2){const x=d+L*v+h*tab[v];if(x<N&&prime[x]&&x>3&&x!==7)hit[x]=1;}
for(const [cap,want,total] of [[100000,4525,9589],[1000000,35657,78495],[10000000,300888,664576]]){
 let k=0,n=0;for(let x=5;x<cap;x++)if(prime[x]&&x!==7){n++;k+=hit[x];}
 chk(n===total&&k===want,'exact counts and deficit');console.log(cap,k,n,n-k);
}
