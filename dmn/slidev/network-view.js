// Also included in the standalone AP export. One rendering loop serves all slide previews.
if (typeof window !== 'undefined' && !window.dmnRenderer && 'DecompressionStream' in window) {
  window.dmnRenderer = true
  const W=480, H=368
  const depth=new Float32Array(W*H), pixels=new ImageData(W,H)
  const modes={'net-sensory':1,'net-attention':2,'net-salience':3,'net-default':4,'net-memory':5,'net-basal':6,'net-arousal':7}
  const reduced=matchMedia('(prefers-reduced-motion: reduce)')
  async function unpack(src) {
    const bytes=Uint8Array.from(atob(src.split(',')[1]), c=>c.charCodeAt(0))
    const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))
    const buffer=await new Response(stream).arrayBuffer(), view=new DataView(buffer)
    const parts=[]
    for(let offset=0;offset<buffer.byteLength;) {
      const n=view.getUint32(offset,true), count=view.getUint32(offset+4,true)
      offset+=8
      const xyz=new Int8Array(buffer,offset,3*n), codes=new Uint8Array(buffer,offset+3*n,n)
      offset+=4*n
      const faces=new Uint16Array(buffer,offset,count)
      for(let i=1;i<count;i++)faces[i]+=faces[i-1]
      offset+=count*2
      parts.push({n,xyz,codes,faces,screen:new Float32Array(3*n)})
    }
    return parts
  }

  function draw(part,index,mode,angle) {
    const {n,xyz,codes,faces,screen:p}=part
    const inset=index===5, cortex=index<2, deep=mode>4
    const c=Math.cos(angle), s=Math.sin(angle), tilt=.23+.17*Math.sin(angle*2)
    const ct=Math.cos(tilt), st=Math.sin(tilt)
    const scale=inset?3.4:mode===7?1.87:2.48
    const precision=cortex?1:inset?4:2
    for(let i=0;i<n;i++) {
      const x=xyz[i]/precision, y=xyz[i+n]/precision+(inset?0:18), z=xyz[i+2*n]/precision-(inset?0:14)
      const d=-c*x-s*y
      p[3*i]=(inset?375:mode===7?178:240)+scale*(s*x-c*y)
      p[3*i+1]=184-scale*(ct*z-st*d)
      p[3*i+2]=scale*(ct*d+st*z)
    }
    const rgba=pixels.data
    for(let f=0;f<faces.length;f+=3) {
      const a=faces[f],b=faces[f+1],e=faces[f+2]
      const x=p[a*3], y=p[a*3+1], z=p[a*3+2]
      const u=p[b*3]-x,v=p[b*3+1]-y,w=p[b*3+2]-z
      const q=p[e*3]-x,r=p[e*3+1]-y,t=p[e*3+2]-z
      const det=u*r-v*q
      if(Math.abs(det)<.01)continue
      const dx=(w*r-v*t)/det,dy=(u*t-w*q)/det
      const light=Math.max(0,(.85+.33*dx+.62*dy)/Math.sqrt(1+dx*dx+dy*dy))
      const shade=.12+.72*light+.12*z/170
      const left=Math.max(0,Math.ceil(x+Math.min(0,u,q))),right=Math.min(W-1,x+Math.max(0,u,q))
      const top=Math.max(0,Math.ceil(y+Math.min(0,v,r))),bottom=Math.min(H-1,y+Math.max(0,v,r))
      for(let j=top;j<=bottom;j++)for(let i=left;i<=right;i++) {
        const ix=i-x,jy=j-y,m=(ix*r-jy*q)/det,h=(jy*u-ix*v)/det
        if(m<0||h<0||m+h>1)continue
        const k=j*W+i, d=z+w*m+t*h
        if(d<=depth[k])continue
        depth[k]=d
        const code=codes[m>h&&m>1-m-h?b:h>1-m-h?e:a]
        const gold=!cortex || (mode>0 && mode<5 && code===mode)
        const intensity=inset?shade*(.65+.12*(code%4)):shade
        rgba[k*4]=gold?220+55*intensity:12+142*shade
        rgba[k*4+1]=gold?103+126*intensity:46+176*shade
        rgba[k*4+2]=gold?6+51*intensity:62+143*shade
        rgba[k*4+3]=cortex&&deep?82:255
      }
    }
  }
  let loading, last='', start=0
  const painted=new WeakMap()
  async function frame() {
    const views=[...document.querySelectorAll('canvas.network-3d')].filter(el=>el.parentElement.getClientRects().length)
    if(document.hidden||!views.length)return
    const parts=await (loading??=unpack(views[0].dataset.mesh))
    const mode=modes[document.documentElement.dataset.dmn]||0
    if(mode!==last){last=mode;start=performance.now()}
    if((!mode||reduced.matches)&&views.every(el=>painted.get(el)===mode))return
    const angle=(mode>4?.55:.15)+(mode&&!reduced.matches?(performance.now()-start)*Math.PI/12000:0)
    pixels.data.fill(0);depth.fill(-Infinity)
    draw(parts[0],0,mode,angle);draw(parts[1],1,mode,angle)
    if(mode>4){
      depth.fill(-Infinity)
      for(const i of mode===7?[3,4,5]:[mode-3])draw(parts[i],i,mode,angle)
    }
    for(const canvas of views){
      canvas.getContext('2d').putImageData(pixels,0,0)
      canvas.classList.add('rendered'); painted.set(canvas,mode)
    }
  }
  const timer=setInterval(()=>frame().catch(err=>{clearInterval(timer);console.error(err)}),50)
}
