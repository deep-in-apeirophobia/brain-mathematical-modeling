<template>
  <div class="atlas">
    <div class="projection">
      <Cortex :view="view" />
      <svg viewBox="0 0 640 496" role="img" :aria-label="regions.map(r => r[2]).join(', ')">
        <g v-for="([x,y],i) in regions" :key="i" :transform="`translate(${x} ${y})`" :color="accent(i)">
          <circle r="34" fill="currentColor" fill-opacity=".23" stroke="white" stroke-opacity=".65" stroke-width="1.5"/>
          <circle r="25" fill="currentColor" fill-opacity=".36"/>
          <circle r="17" fill="currentColor" stroke="#fffcf5" stroke-width="3"/>
          <text y="7" text-anchor="middle">{{ i+1 }}</text>
        </g>
      </svg>
      <div class="direction">{{ view === 'inner' ? 'Back ← Inner surface → Front' : 'Front ← Outer surface → Back' }}</div>
    </div>
    <div class="key">
      <div v-for="([,,label,detail],i) in regions" :key="label" :style="{ '--accent': accent(i) }">
        <strong><span>{{ i+1 }}</span>{{ label }}</strong>
        <div>{{ detail }}</div>
      </div>
    </div>
  </div>
</template>

<script setup>
defineProps({ view: String, regions: Array })

const palette = ['#ad452c', '#006f68', '#59539b']
const accent = i => palette[i % palette.length]
</script>

<style scoped>
.atlas{display:grid;grid-template-columns:435px 1fr;gap:26px;align-items:center;margin-top:-30px}
.projection{position:relative;height:351px}
.projection .model,svg{position:absolute;inset:0;width:100%;height:auto}
.projection :deep(canvas){cursor:default}
.projection svg text{font:700 20px system-ui;fill:white}
.direction{position:absolute;bottom:0;width:100%;display:flex;align-items:center;gap:12px;font-size:15px;color:#08746b}
.direction::before,.direction::after{content:'';flex:1;height:1px;background:#b2c9c4}
.key{display:grid;gap:18px;font-size:18px;line-height:1.3}
.key>div{
  border-left:3px solid var(--accent);
  padding:7px 4px 8px 14px;
  background:linear-gradient(90deg,color-mix(in srgb,var(--accent) 7%,transparent),transparent);
}
.key strong{display:flex;align-items:center;gap:9px;color:var(--accent);font-size:20px;margin-bottom:4px}
.key span{flex:none;width:21px;line-height:21px;text-align:center;border-radius:50%;background:var(--accent);color:white;font-size:13px}
.key:has(> :nth-child(3)){gap:10px;font-size:17px}
</style>
