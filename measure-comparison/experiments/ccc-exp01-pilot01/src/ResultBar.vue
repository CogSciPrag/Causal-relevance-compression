<template>
  <!-- Horizontal bar split into effect present | absent. Segments come from
       barSegments() in App.vue; the styles (.bar...) are there as well. -->
  <div class="bar">
    <div
      v-for="seg in segments"
      :key="seg.key"
      :class="['bar-part', 'bar-' + seg.key, { narrow: seg.narrow }]"
      :style="{ width: seg.pct + '%' }"
    >
      <img :src="seg.image" alt="">
      <span class="bar-label">{{ seg.label }}</span>
    </div>
  </div>
</template>

<script>
export default {
  name: 'ResultBar',
  props: {
    segments: { type: Array, required: true }
  }
};
</script>
