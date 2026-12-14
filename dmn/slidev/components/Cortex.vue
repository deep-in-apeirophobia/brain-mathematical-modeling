<template>
  <div class="model">
    <canvas ref="surface" width="640" height="496" aria-label="Left cerebral hemisphere" @click.stop="paused = !paused" />
    <template v-if="!view">Left hemisphere · Click to {{ paused ? 'rotate' : 'pause' }}</template>
  </div>
</template>

<script>
import mesh from '../cortex.bin?url'
export default {
  props: { view: String },
  data: () => ({paused: matchMedia('(prefers-reduced-motion: reduce)').matches}),
  beforeUnmount() { clearInterval(this.timer) },
  async mounted() {
    const data = await (await fetch(mesh)).arrayBuffer()
    const canvas = this.$refs.surface
    if (!canvas) return
    const ctx = canvas.getContext('2d')
    const xyz = new Float32Array(data, 0, 10242 * 3)
    const faces = new Uint16Array(data, xyz.byteLength)
    const image = ctx.createImageData(640,496)
    const depth = new Float32Array(640*496)
    const pts = new Float32Array(xyz.length)
    let angle = this.view === 'inner' ? Math.PI : 0
    function render() {
      const c = Math.cos(angle), s = Math.sin(angle)
      depth.fill(-Infinity)
      image.data.fill(0)
      for (let i=0;i<xyz.length;i+=3) {
        const x=xyz[i]+34, y=xyz[i+1]+18, z=xyz[i+2]-15
        pts[i]=320+3.45*(s*x-c*y)
        pts[i+1]=248-3.45*z
        pts[i+2]=-c*x-s*y
      }
      // Rasterize the cortical triangles with a depth buffer, including on machines without WebGL.
      for(let f=0;f<faces.length;f+=3) {
        const a=3*faces[f], b=3*faces[f+1], d=3*faces[f+2]
        const x=pts[a], y=pts[a+1], z=pts[a+2]
        const u=pts[b]-x,v=pts[b+1]-y,w=pts[b+2]-z
        const p=pts[d]-x,q=pts[d+1]-y,r=pts[d+2]-z
        const area=u*q-v*p
        if(Math.abs(area)<0.01) continue
        const dx=(w*q-v*r)/area, dy=(u*r-w*p)/area
        const light=Math.max(0,(1+1.4*dx+2.1*dy)/Math.hypot(1,3.45*dx,3.45*dy))
        const shade=Math.min(1,0.12+0.58*light+z/140)
        for(let j=Math.ceil(y+Math.min(0,v,q));j<=y+Math.max(0,v,q);j++) {
          for(let i=Math.ceil(x+Math.min(0,u,p));i<=x+Math.max(0,u,p);i++) {
            const ix=i-x, jy=j-y
            const m=(ix*q-jy*p)/area, n=(jy*u-ix*v)/area
            if(m<0 || n<0 || m+n>1) continue
            const h=z+m*w+n*r, k=j*640+i
            if(depth[k]>=h) continue
            depth[k]=h
            image.data[4*k]=12+142*shade
            image.data[4*k+1]=46+176*shade
            image.data[4*k+2]=62+143*shade
            image.data[4*k+3]=255
          }
        }
      }
      ctx.putImageData(image,0,0)
    }
    render()
    if (this.view) return
    this.timer=setInterval(()=>{
      if(this.paused || document.hidden || !canvas.getClientRects().length) return
      angle+=0.018
      render()
    },50)
  },
}
</script>

<style scoped>
.model{position:absolute;right:40px;top:137px;width:365px;text-align:center;color:#08746b;font-size:16px}
canvas{width:100%;cursor:pointer}
</style>
