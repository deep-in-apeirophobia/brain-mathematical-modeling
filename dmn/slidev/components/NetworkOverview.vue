<template>
  <div class="overview">
    <div class="region-bar"><button v-for="name in ['Front','Back','Side']" :key="name" :data-region="name.toLowerCase()">{{name}}</button></div>
    <Cortex class="inner" view="inner" />
    <Cortex class="outer" view="outer" />
    <svg viewBox="0 0 850 310" aria-label="Two views of the left hemisphere, with arcs linking four representative DMN regions">
      <g fill="none" stroke="#e46c35" stroke-width="3">
        <path d="M146 151 Q214 40 315 174 M315 174 Q506 -46 695 144 M695 144 Q687 223 622 215" stroke="#fff1b7" stroke-width="6" />
        <path d="M146 151 Q214 40 315 174 M315 174 Q506 -46 695 144 M695 144 Q687 223 622 215"/>
        <path d="M146 151 L77 39 H8 M315 174 L363 277 H388 M695 144 L773 39 H841 M622 215 L544 277 H465" stroke-width="2"/>
      </g>
      <g v-for="(pt,i) in [[146,151],[315,174],[695,144],[622,215]]" :key="i" :data-region="['back','front','side','side'][i]" :transform="`translate(${pt})`">
        <circle class="halo" r="39" fill="#ffd769" stroke="#fff" stroke-width="3"/>
        <circle r="18" fill="#ffb462" opacity=".55"/><circle r="8" fill="#d74f1b" stroke="white" stroke-width="3"/>
      </g>
      <text data-region="back" x="8" y="29">Posterior cingulate</text><text data-region="side" x="841" y="29" text-anchor="end">Angular gyrus</text>
      <text data-region="front" x="388" y="302" text-anchor="end">Medial prefrontal cortex</text><text data-region="side" x="465" y="302">Lateral temporal cortex</text>
    </svg>
    <div class="labels"><span>Inner surface</span><span>Outer surface</span></div>
  </div>
</template>
<script setup>
import '../regions.js'
</script>
<style scoped>
.overview{position:relative;height:310px;margin-top:-22px}
.overview .model{width:326px;top:34px;right:auto}
.overview .inner{left:36px}.overview .outer{left:464px}
.overview svg{position:absolute;inset:0;width:100%}
.overview svg text{font:600 19px system-ui;fill:#142f3e}
.labels{position:absolute;bottom:1px;left:8px;right:8px;display:flex;justify-content:space-between;font-size:16px;color:#08746b}
</style>
