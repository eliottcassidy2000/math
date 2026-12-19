# Omit the entire cap-eight bucket: 2,991 extra source bits and no interior reads

In the [certified rounded-bucket model](https://github.com/eliottcassidy2000/math/blob/750e18c1b7e178053d717347c408dbf6340192b0/research/gauss-gilbreath-dyadic-bucket-floor-wall-free-audit.md), the 5,309-bit count fully identifies the source. That is unnecessary if the certificate may reset six rows later. Keep only the supplied parity and bucket at every one of the 2,318 cap-eight sites, and identify all other source sites exactly using the same bit policy. Six-level shared cones certify every wall, with **2,991 extra source bits, zero off-wall bits**, and a full binary reset at depth **70**. All required wall values up to and including that depth have support contained in {0,1}; then the XOR tail certifies the rest.

A related preset retains a reset at 64 while saving 2,048 source bits. List the cap-eight indices B in increasing order, and omit only B[floor(j·2318/2048)] for j=0,…,2047. This costs **3,261** extra bits, with no off-wall queries. The rule uses the supplied bucket labels to select addresses; it does not inspect an unqueried value. Neither budget is claimed optimal.

Replay: use the standalone rounded-bucket code. Add an optional parameter omit=new Set() to pass and change its source `let unread=M-2` to `let unread=omit.has(i)?0:M-2`. Then replace the return loop inside the wrapper by:
~~~js
 const B=Array.from(a.keys()).filter(i=>Math.min(H,2**Math.ceil(Math.log2(a[i])))===8);
 if(B.length!==2318)throw Error("bucket");
 for(const [n,cost,reset] of [[2318,2991,70],[2048,3261,64]]){
  const omit=new Set(Array.from({length:n},(_,j)=>B[Math.floor(j*B.length/n)]));
  const z=pass(6,2,3,16,1,omit);
  if(z.sbits!==cost||z.bits||z.bad||z.reset!==reset)throw Error(JSON.stringify(z));
 }
~~~
Remove the wrapper's old output assertions when replacing its return loop. All data are for the measured finite panel; a bare upper bound instead of the certified least rounded bucket would not justify this certificate.