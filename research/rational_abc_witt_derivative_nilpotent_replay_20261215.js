const choose=(n,k)=>{let a=1n;for(let j=1n;j<=k;j++)a=a*(n-j+1n)/j;return a;};
const ord=(p,t,n)=>{for(let j=0n;j<=n;j++)if(n-j<t&&choose(n,j)%p)return j;throw Error("unreachable");};
let count=0;
for(const p of [2n,3n,5n,7n])for(let t=1n;t<=13n;t++){let B=1n;while(B<t)B*=p;for(let n=0n;n<=160n;n++){const a=ord(p,t,n);if(a!==(n/B)*B+ord(p,t,n%B))throw Error("return");if(a<(n>=t?n-t+1n:0n))throw Error("budget");count++;}}
console.log({count});
