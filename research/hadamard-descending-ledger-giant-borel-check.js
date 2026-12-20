const f=n=>n<2?1n:BigInt(n)*f(n-1), G=n=>n===1?1n:2n**BigInt(n-1)*BigInt(n)**BigInt(Math.max(n-3,0))/(n===2?2n:1n);
function* comp(n,k){if(k===1){yield [n];return;}for(let a=1;a<=n-k+1;a++)for(const p of comp(n-a,k-1))yield [a,...p];}
function top(s){if(s.length===1)return 1n;let q=0n;for(let j=0;j<s.length-1;j++){const t=s.slice(0,-1);t[j]+=s.at(-1);q+=BigInt(s[j]*s.at(-1))*top(t);}return q;}
function starCount(k,g){let c=0;function go(a,m){if(!a.length){c++;return;}const j=Math.max(m,...a);for(const i of a)if(Math.max(m,i)===j)go(a.filter(u=>u!==i),Math.min(i,m));}go([...Array(k).keys()].filter(i=>i!==g),g);return c;}
let total=0;for(let n=2;n<=12;n++)for(let k=2;k<=Math.min(6,n);k++){let sum=0n;for(const a of comp(n,k)){let assignments=f(n-k)/a.reduce((b,x)=>b*f(x-1),1n);sum+=assignments*a.reduce((b,x)=>b*G(x),1n)*top(a);}if(sum!==G(n))throw Error('normalization '+[n,k]);total++;}
for(let k=2;k<=10;k++)for(let g=0;g<k;g++)if(starCount(k,g)!==2**Math.max(0,g-1))throw Error('star order');
console.log(total+' size normalizations and 54 star counts');