function calc(rows){
let n=rows.length,F=(1<<n)-1;const E=new Int32Array((F+1)*n),S=new Int32Array(E.length),H=new Int32Array(F+1),R=new Int32Array(n),D=new Int32Array(n*n);H[0]=1;
for(let a=1;a<=F;a++)for(let x=a;x;x&=x-1){let z=x&-x,i=31-Math.clz32(z),b=a^z,e=0,s=0;if(!b){e=s=1;}else for(let y=b;y;y&=y-1){let w=y&-y,j=31-Math.clz32(w);if(rows[i]&w)s+=S[b*n+j];else e+=E[b*n+j];} E[a*n+i]=e;S[a*n+i]=s;H[a]+=e;}
for(let a=1;a<=F;a++){let b=F^a;for(let x=a;x;x&=x-1){let i=31-Math.clz32(x&-x);R[i]+=S[a*n+i]*H[b];if(E[a*n+i])for(let y=b;y;y&=y-1){let j=31-Math.clz32(y&-y);D[i*n+j]+=E[a*n+i]*S[b*n+j];}}}
return [H[F],R,D];}
function profile(H,R,D,m){let n=R.length,A=H,B=0;for(let x=m;x;x&=x-1){let i=31-Math.clz32(x&-x);B+=R[i];for(let y=m;y;y&=y-1){let j=31-Math.clz32(y&-y);A-=D[i*n+j];}}return [A,B];}
function expand(rows,m,k){let n=rows.length,z=n+k;return [...rows.map((r,i)=>r+(((1<<(k+1))-1)<<n)-((m>>i&1)<<z)),...Array.from({length:k},(_,i)=>((1<<z+1)-1)^((1<<n+i+1)-1)),m];}
function check(r){return r.every((v,i)=>!(v&1<<i)&&r.every((w,j)=>i==j||((v>>j^w>>i)&1)==1));}
const data={
  "profiles": [
    {
      "d": 0,
      "a": 9,
      "j": 0,
      "m": 1,
      "rows": [
        22,
        8,
        2,
        5,
        14,
        31
      ]
    },
    {
      "d": 1,
      "a": 17,
      "j": 0,
      "m": 1,
      "rows": [
        6,
        8,
        42,
        1,
        15,
        27
      ]
    },
    {
      "d": 1,
      "a": 19,
      "j": 0,
      "m": 1,
      "rows": [
        18,
        12,
        1,
        5,
        46,
        15
      ]
    },
    {
      "d": 2,
      "a": 33,
      "j": 1,
      "m": 1,
      "rows": [
        34,
        16,
        3,
        7,
        13,
        30
      ]
    },
    {
      "d": 2,
      "a": 35,
      "j": 1,
      "m": 1,
      "rows": [
        8,
        29,
        57,
        16,
        33,
        75,
        31
      ]
    },
    {
      "d": 2,
      "a": 37,
      "j": 3,
      "m": 68,
      "rows": [
        62,
        124,
        24,
        48,
        96,
        68,
        13
      ]
    },
    {
      "d": 2,
      "a": 39,
      "j": 1,
      "m": 32,
      "rows": [
        246,
        100,
        80,
        119,
        34,
        4,
        48,
        126
      ]
    },
    {
      "d": 3,
      "a": 65,
      "j": 2,
      "m": 8,
      "rows": [
        94,
        124,
        56,
        48,
        96,
        65,
        12
      ]
    },
    {
      "d": 3,
      "a": 67,
      "j": 5,
      "m": 12,
      "rows": [
        62,
        124,
        24,
        240,
        32,
        68,
        149,
        55
      ]
    },
    {
      "d": 3,
      "a": 69,
      "j": 2,
      "m": 8,
      "rows": [
        94,
        92,
        120,
        48,
        96,
        3,
        40
      ]
    },
    {
      "d": 3,
      "a": 71,
      "j": 2,
      "m": 16,
      "rows": [
        126,
        124,
        248,
        240,
        32,
        64,
        144,
        51
      ]
    },
    {
      "d": 3,
      "a": 73,
      "j": 4,
      "m": 65,
      "rows": [
        14,
        124,
        24,
        112,
        33,
        69,
        21
      ]
    },
    {
      "d": 3,
      "a": 75,
      "j": 2,
      "m": 8,
      "rows": [
        78,
        60,
        120,
        16,
        33,
        9,
        58
      ]
    },
    {
      "d": 3,
      "a": 77,
      "j": 5,
      "m": 20,
      "rows": [
        126,
        124,
        184,
        48,
        224,
        64,
        140,
        43
      ]
    },
    {
      "d": 3,
      "a": 79,
      "j": 2,
      "m": 16,
      "rows": [
        30,
        92,
        120,
        48,
        32,
        67,
        25
      ]
    },
    {
      "d": 4,
      "a": 129,
      "j": 3,
      "m": 16,
      "rows": [
        30,
        112,
        66,
        54,
        36,
        69,
        25
      ]
    },
    {
      "d": 4,
      "a": 131,
      "j": 5,
      "m": 20,
      "rows": [
        246,
        116,
        168,
        179,
        68,
        208,
        12,
        82
      ]
    },
    {
      "d": 4,
      "a": 133,
      "j": 5,
      "m": 40,
      "rows": [
        52,
        53,
        24,
        163,
        72,
        20,
        47,
        119
      ]
    },
    {
      "d": 4,
      "a": 135,
      "j": 4,
      "m": 64,
      "rows": [
        196,
        157,
        128,
        181,
        69,
        151,
        174,
        16
      ]
    },
    {
      "d": 4,
      "a": 137,
      "j": 3,
      "m": 1,
      "rows": [
        48,
        21,
        105,
        19,
        68,
        26,
        43
      ]
    },
    {
      "d": 4,
      "a": 139,
      "j": 5,
      "m": 192,
      "rows": [
        240,
        237,
        41,
        193,
        110,
        200,
        132,
        20
      ]
    },
    {
      "d": 4,
      "a": 141,
      "j": 3,
      "m": 1,
      "rows": [
        160,
        121,
        123,
        225,
        233,
        192,
        129,
        6
      ]
    },
    {
      "d": 4,
      "a": 143,
      "j": 3,
      "m": 64,
      "rows": [
        478,
        364,
        96,
        356,
        366,
        449,
        256,
        350,
        4
      ]
    },
    {
      "d": 4,
      "a": 145,
      "j": 5,
      "m": 24,
      "rows": [
        250,
        192,
        195,
        150,
        38,
        206,
        152,
        16
      ]
    },
    {
      "d": 4,
      "a": 147,
      "j": 3,
      "m": 128,
      "rows": [
        228,
        245,
        136,
        211,
        165,
        12,
        180,
        32
      ]
    },
    {
      "d": 4,
      "a": 149,
      "j": 5,
      "m": 160,
      "rows": [
        226,
        196,
        241,
        119,
        163,
        2,
        176,
        40
      ]
    },
    {
      "d": 4,
      "a": 151,
      "j": 5,
      "m": 6,
      "rows": [
        210,
        80,
        35,
        103,
        108,
        3,
        36,
        126
      ]
    },
    {
      "d": 4,
      "a": 153,
      "j": 3,
      "m": 32,
      "rows": [
        174,
        108,
        192,
        228,
        175,
        4,
        177,
        34
      ]
    },
    {
      "d": 4,
      "a": 155,
      "j": 6,
      "m": 6,
      "rows": [
        478,
        360,
        98,
        356,
        366,
        193,
        256,
        350,
        36
      ]
    },
    {
      "d": 4,
      "a": 157,
      "j": 3,
      "m": 1,
      "rows": [
        4,
        213,
        152,
        99,
        73,
        215,
        5,
        89
      ]
    },
    {
      "d": 4,
      "a": 159,
      "j": 3,
      "m": 32,
      "rows": [
        124,
        9,
        122,
        96,
        170,
        2,
        50,
        111
      ]
    }
  ],
  "exceptions": {
    "205": [
      158,
      252,
      120,
      240,
      32,
      193,
      145,
      20
    ],
    "403": [
      158,
      124,
      56,
      240,
      96,
      193,
      5,
      86
    ],
    "409": [
      30,
      252,
      56,
      112,
      224,
      193,
      133,
      13
    ],
    "413": [
      222,
      60,
      120,
      112,
      224,
      193,
      130,
      14
    ],
    "739": [
      222,
      124,
      120,
      48,
      224,
      193,
      136,
      270,
      127
    ],
    "749": [
      126,
      28,
      184,
      112,
      224,
      66,
      134,
      299,
      127
    ],
    "803": [
      384,
      413,
      353,
      277,
      325,
      475,
      139,
      284,
      64
    ],
    "805": [
      8,
      345,
      387,
      132,
      365,
      143,
      429,
      19,
      169
    ],
    "811": [
      386,
      24,
      347,
      337,
      257,
      287,
      179,
      318,
      66
    ],
    "817": [
      8,
      461,
      145,
      404,
      483,
      15,
      429,
      33,
      165
    ],
    "821": [
      298,
      272,
      195,
      406,
      453,
      478,
      395,
      259,
      4
    ],
    "823": [
      402,
      272,
      27,
      499,
      32,
      327,
      23,
      374,
      84
    ],
    "827": [
      260,
      341,
      256,
      263,
      237,
      143,
      45,
      79,
      240
    ],
    "1499": [
      284,
      137,
      226,
      36,
      14,
      19,
      187,
      313,
      126
    ]
  }
};
function expect(x,y){if(x!==y)throw Error(x+" != "+y);}
for(const {d,a,j,m,rows} of data.profiles){
 expect(check(rows),true);
 const [A,B]=profile(...calc(rows),m);
 expect(A,a); expect(B,21*2**j);
 for(let k=1;k<=3;k++){
  const h=a+21*2**(k+d),sp=k+d-j;
  const w=sp>=1?expand(rows,m,sp):data.exceptions[h];
  expect(check(w),true);expect(calc(w)[0],h);
 }
}
for(const {a,j,m,rows} of data.profiles)for(let s=1;s<=3;s++){const w=expand(rows,m,s);expect(check(w),true);expect(calc(w)[0],a+21*2**(j+s));}
for(const [h,rows] of Object.entries(data.exceptions)){expect(check(rows),true);expect(calc(rows)[0],+h);}
for(let d=0;d<=4;d++){
 const got=new Set(data.profiles.filter(x=>x.d===d).map(x=>x.a));
 expect(got.size,2**d);
 for(let a=8*2**d+1;a<10*2**d;a+=2)expect(got.has(a),true);
}
console.log("verified",data.profiles.length,"profiles and",Object.keys(data.exceptions).length,"direct exceptions");