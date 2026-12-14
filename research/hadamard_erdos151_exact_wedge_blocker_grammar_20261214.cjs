const pairs=Array.from({length:5},(_,a)=>Array.from({length:4-a},(_,j)=>[a,a+j+1])).flat();
function check(N,E){
 const A=Array.from({length:N},()=>new Int8Array(N));
 E.forEach(([a,b],i)=>A[a][b]=A[b][a]=i+1);
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)if(A[a][b]&&A[a][c]&&A[b][c])return false;
 let k23=false,s=0,W=[];
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++){let m=0;for(let c=0;c<N;c++)if(A[a][c]&&A[b][c])m++;s+=m*(m-1)/2;if(m>=3)k23=true;}
 for(let b=0;b<N;b++)for(let a=0;a<N;a++)for(let c=a+1;c<N;c++)if(A[a][b]&&A[c][b])W.push([[A[a][b]-1,c],[A[c][b]-1,a]]);
 if(s%2)throw Error('square pairing');
 const seen=E.map(()=>[]);
 function rec(i){if(i===W.length)return 1;let n=0;
 for(const [e,r] of W[i])if(seen[e].every(t=>!A[t][r])){seen[e].push(r);n+=rec(i+1);seen[e].pop();}
 return n;
 }
 const observed=rec(0),prediction=k23?0:2**(W.length-3*s/2);
 if(observed!==prediction)throw Error(JSON.stringify({E,observed,prediction}));
 return true;
}
let t=0;for(let mask=0;mask<1024;mask++)t+=Number(check(5,pairs.filter((_,i)=>mask>>i&1)));
const R=Array.from({length:9},(_,i)=>[Math.floor(i/3),3+i%3]);
for(let mask=0;mask<512;mask++)check(6,R.filter((_,i)=>mask>>i&1));
if(t!==388)throw Error('incomplete five-site audit');
console.log({triangleFreeFiveSite:t,bipartiteThreeByThree:512});