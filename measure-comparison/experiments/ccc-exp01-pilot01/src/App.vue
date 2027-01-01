<template>
  <Experiment title="Summarizing scientific findings">
    <InstructionScreen title="Instructions">
      <p>
        In this study you will be asked to consider findings from four fictional scientific reports and indicate how you would summarise the findings of each.
        </p>
        <p>
        Please read the information carefully – your responses are crucial for our research!
      </p>

      <div v-if="$magpie.debug" class="debug-info">
        <strong>DEBUG – sampled condition</strong><br>
        <span v-for="block in trial.blocks" :key="block.index">
          report {{ block.index + 1 }}: {{ block.vignette }} {{ block.type }}-{{ block.variant }}
          (p = {{ block.probabilities }})<br>
        </span>
      </div>
    </InstructionScreen>

    <template v-for="(block, b) in trial.blocks">
    <InstructionScreen :key="'intro-' + b" title="Instructions">

      <p>
        {{ b === 0 ? 'First, a group of scientists' : 'Next, the scientists' }} conducted experiments with {{ block.introduction }}, as shown in the illustration on the right.
      </p>
      <div class="img-row">
        <img :src="block.images.absent">
        <img :src="block.images.present">
      </div>
      <p>
       The following page displays the results published in their report, followed by several pairs of statements. For each pair, you will choose the statement you prefer.
      </p>
    </InstructionScreen>

    <Screen :key="'choice-' + b" label="choice">
      <Slide>
        <h1>{{ block.vignette }}</h1>

        <div class="text-block">
          <p>
            The scientists conducted controlled experiments that involved <span v-html="hl(block.description, block)" />
            These experimental conditions match exactly those in nature, where {{ block.subjects }} are found equally often under each of the four {{ block.type === '2V' ? 'combinations' : 'conditions' }} and under no others.
          </p>
          <p>
            Across all experimental conditions, the researchers observed that <strong>{{ block.averagePct }}%</strong> of {{ block.subjects }} {{ block.outcomePast }}, which also matches the frequency with which {{ block.subjects }} found in nature {{ block.outcomeNature }}.
          </p>
          <div :class="['findings', { 'labels-below': hasNarrow(block.overallSegments) }]">
            <div class="finding">
              <div class="finding-head">
                <span class="overall-label">across all experimental conditions</span>
              </div>
              <ResultBar class="bar-overall" :segments="block.overallSegments" />
            </div>
          </div>
          <p class="results-intro">The results from the researchers' careful experiments are shown below:</p>
          <div :class="['findings', { 'labels-below': block.rows.some((row) => hasNarrow(row.segments)) }]">
            <div v-for="(row, i) in block.rows" :key="i" class="finding">
              <div class="finding-head">
                <span class="manipulation" v-html="hl(row.manipulation, block)" />
              </div>
              <ResultBar :segments="row.segments" />
            </div>
          </div>
        </div>

        <button v-if="!showPairs[b]" @click="revealPairs(b)">Next</button>

        <template v-else>
          <div class="text-block">
            <p>
              Which of these two statements would you rather include in your
              summary of the findings of this report? Please click on the statement you prefer.
            </p>

            <div class="pair" role="radiogroup">
              <div
                v-for="side in ['left', 'right']"
                :key="current[b] + side"
                :class="['choice', { chosen: choices[b][current[b]] === side }]"
                role="radio"
                tabindex="0"
                :aria-checked="String(choices[b][current[b]] === side)"
                @click="choose(b, side)"
                @keydown.enter.prevent="choose(b, side)"
                @keydown.space.prevent="choose(b, side)"
              >
                <span v-html="hl(block.pairs[current[b]][side].statement, block)" />
              </div>
            </div>
            <p class="hint">{{ current[b] + 1 }} of {{ block.pairs.length }}</p>
          </div>

          <button
            :disabled="!choices[b][current[b]]"
            :style="{ visibility: choices[b][current[b]] ? 'visible' : 'hidden' }"
            @click="nextPair(b)"
          >Next</button>
        </template>
      </Slide>
    </Screen>

    <Screen :key="'comprehension-' + b" label="comprehension">
      <Slide>
        <div class="text-block">
          <p>What is the name of the {{ block.comprehension.subject }} studied in the report you were asked to summarize on the previous pages?</p>
          <MultipleChoiceInput
            :options="block.comprehensionOptions"
            :response="compResponse[b]"
            @update:response="$set(compResponse, b, $event)"
          />
        </div>
        <button
          :disabled="compResponse[b] === null"
          :style="{ visibility: compResponse[b] === null ? 'hidden' : 'visible' }"
          @click="saveComprehension(b)"
        >Next</button>
      </Slide>
    </Screen>
    </template>

    <PostTestScreen />

    <SubmitResultsScreen />
  </Experiment>
</template>

<script>
import _ from 'lodash';
import ResultBar from './ResultBar.vue';
import vignettes from './trials/vignettes.csv';
import probabilities from './trials/probabilities.csv';
import statements from './trials/statements.csv';
import comprehension from './trials/comprehension.csv';

// Design: every participant sees the four conditions 1V-A, 1V-B, 2V-A and 2V-B
// (type-variant) in random order. The four vignettes are randomly assigned to them,
// one vignette per condition.
const CONDITIONS = [
  { type: '1V', variant: 'A' },
  { type: '1V', variant: 'B' },
  { type: '2V', variant: 'A' },
  { type: '2V', variant: 'B' }
];
const sampledConditions = _.shuffle(CONDITIONS);
const sampledVignettes = _.shuffle(_.uniq(vignettes.map((r) => r.vignette)));
if (sampledVignettes.length !== CONDITIONS.length) {
  throw new Error(`Expected ${CONDITIONS.length} vignettes, found ${sampledVignettes.length}`);
}

// Bar parts below this percentage are too narrow for icon + label side by side:
// they show only the icon, with the label directly below the bar.
const MIN_PCT_FOR_LABEL = 25;

// The two parts of a result bar (effect present | absent), widths in %. The label of
// "present" includes its percentage, e.g. "30% blue wings".
// Empty parts (0%) are left out.
function barSegments(pct, labels, images) {
  return [
    { key: 'present', pct, label: `${pct}% ${labels.present}`, image: images.miniPresent },
    { key: 'absent', pct: 100 - pct, label: labels.absent, image: images.miniAbsent }
  ]
    .filter((seg) => seg.pct > 0)
    .map((seg) => ({ ...seg, narrow: seg.pct < MIN_PCT_FOR_LABEL }));
}

// Colours every manipulation term: <span class="manip manip-k">, k = 1..4 = the value's
// position in the `highlight` column of vignettes.csv ("|" between values, ";" between
// alternative wordings of one value). Matching is case-insensitive and on whole words;
// terms may contain spaces and punctuation, e.g. "high (50% or above)";
// longer terms are matched first, so "unshaken" is not coloured as "un" + "shaken".
// Text is HTML-escaped first; only the plain formatting tags <b>, <i>, <strong>, <em>
// (no attributes) are let through, so they can be used in the CSV files.
function highlight(text, levels) {
  const escaped = _.escape(text);
  const colourOf = {};
  levels.forEach((terms, k) => terms.forEach((t) => (colourOf[t.toLowerCase()] = k + 1)));
  const terms = Object.keys(colourOf);
  const pattern = _.sortBy(terms, (t) => -t.length).map(_.escapeRegExp).join('|');
  const coloured = !terms.length
    ? escaped
    : escaped.replace(
        // "not preceded/followed by a word character" instead of \b, so terms may
        // start or end with punctuation, e.g. "high (50% or above)"
        // (prefix captured instead of a lookbehind, for older Safari)
        new RegExp(`(^|\\W)(${pattern})(?!\\w)`, 'gi'),
        (m, pre, t) => `${pre}<span class="manip manip-${colourOf[t.toLowerCase()]}">${t}</span>`
      );
  return coloured.replace(/&lt;(\/?)(b|i|strong|em)&gt;/gi, '<$1$2>');
}

// Every statement paired once with every other one (4 statements: 6 pairs,
// 5 statements: 10 pairs), in random order and with random left/right position.
function makePairs(items) {
  const pairs = items.flatMap((x, i) => items.slice(i + 1).map((y) => _.shuffle([x, y])));
  return _.shuffle(pairs).map(([left, right]) => ({ left, right }));
}

function makeBlock(vignette, type, variant) {
  const vig = vignettes.find((r) => r.vignette === vignette && r.type === type);
  if (!vig) {
    throw new Error(`No row in vignettes.csv for vignette=${vignette}, type=${type}`);
  }
  const probs = probabilities.find((r) => r.type === type && r.variant === variant);
  if (!probs) {
    throw new Error(`No row in probabilities.csv for type=${type}, variant=${variant}`);
  }
  const comp = comprehension.find((r) => r.vignette === vignette);
  if (!comp) {
    throw new Error(`No row in comprehension.csv for vignette=${vignette}`);
  }
  const pcts = [probs.p1, probs.p2, probs.p3, probs.p4];
  // mean outcome frequency across the four conditions (equal n per condition),
  // rounded to at most one decimal
  const averagePct =
    Math.round((pcts.reduce((a, p) => a + Number(p), 0) / pcts.length) * 10) / 10;
  const images = vignetteImages(vignette);
  // short labels inside the two bar parts, e.g. "lost legs" / "kept legs"
  const labels = { present: vig.label_present, absent: vig.label_absent };

  // id = row order within this vignette x type x variant
  const blockStatements = statements
    .filter(
      (r) => r.vignette === vignette && r.type === type && r.variant === variant
    )
    .map((r, i) => ({ ...r, id: i + 1 }));
  if (blockStatements.length === 0) {
    throw new Error(
      `No statements found in statements.csv for vignette=${vignette}, type=${type}, variant=${variant}`
    );
  }

  return {
    vignette,
    type,
    variant,
    introduction: vig.introduction,
    images,
    comprehension: comp,
    // answer options in random order (shuffled once, so stable across re-renders)
    comprehensionOptions: _.shuffle(
      [1, 2, 3, 4].map((k) => comp[`option_${k}`])
    ),
    probabilities: pcts.join('|'),
    averagePct,
    // bar parts for that mean
    overallSegments: barSegments(averagePct, labels, images),
    description: vig.description,
    // word forms for the base-rate paragraph, e.g. "Chapagite rocks" / "developed fissures"
    // (in the experiments) / "have fissures" (in nature)
    subjects: vig.subjects,
    outcomePast: vig.outcome_past,
    outcomeNature: vig.outcome_nature,
    // terms to colour in description, findings and statements: one array of
    // alternative wordings per value (index = colour - 1)
    highlightLevels: (vig.highlight || '')
      .split('|')
      .filter(Boolean)
      .map((lvl) => lvl.split(';')),
    // findings: manipulation label (manipulation_k column) + percentage + bar parts
    rows: pcts.map((p, i) => ({
      manipulation: vig[`manipulation_${i + 1}`],
      pct: p,
      segments: barSegments(Number(p), labels, images)
    })),
    // all pairs of statements, in random order and with random sides
    pairs: makePairs(blockStatements)
  };
}

// Images live in public/img/ and are copied as-is into the build. Prefix with
// BASE_URL so paths also resolve under the GitHub Pages subpath (see vue.config.js).
// Naming: <vignette>_0/1.png (effect absent/present), mini_<vignette>_0/1.png (small versions).
const imgPath = (file) => `${process.env.BASE_URL}img/${file}`;

function vignetteImages(v) {
  const name = v.toLowerCase();
  return {
    absent: imgPath(`${name}_0.png`),
    present: imgPath(`${name}_1.png`),
    miniAbsent: imgPath(`mini_${name}_0.png`),
    miniPresent: imgPath(`mini_${name}_1.png`)
  };
}

// One block per condition, in presentation order; block.index = position
// (indexes the choice state)
const blocks = sampledConditions.map((c, i) => ({
  ...makeBlock(sampledVignettes[i], c.type, c.variant),
  index: i
}));

const trial = {
  blocks,
  // e.g. "Drol_2V-A|Bricofly_1V-B|Filigan_1V-A|Chapagite_2V-B": presentation order
  group: blocks.map((bl) => `${bl.vignette}_${bl.type}-${bl.variant}`).join('|'),
  // e.g. "2V-A|1V-B|1V-A|2V-B": conditions in presentation order
  order: blocks.map((bl) => `${bl.type}-${bl.variant}`).join('|')
};

export default {
  name: 'App',
  components: { ResultBar },
  data() {
    return {
      trial,
      // one entry per block (index = presentation order)
      // per block and pair: 'left', 'right' or null (no choice yet)
      choices: trial.blocks.map((bl) => bl.pairs.map(() => null)),
      showPairs: trial.blocks.map(() => false),
      // index of the pair currently shown, per block
      current: trial.blocks.map(() => 0),
      // per block and pair: ms from showing the pair to clicking "Next"
      choiceTime: trial.blocks.map(() => []),
      pairStart: null,
      readingTime: trial.blocks.map(() => null),
      // one comprehension response per block
      compResponse: trial.blocks.map(() => null)
    };
  },
  created() {
    // Condition info is attached to every row of the results.
    this.$magpie.addExpData({
      ...Object.fromEntries(blocks.map((bl, i) => [`vignette_${i + 1}`, bl.vignette])),
      group: trial.group,
      order: trial.order
    });
  },
  methods: {
    // Text with the block's manipulation terms coloured (HTML, use with v-html)
    hl(text, block) {
      return highlight(text, block.highlightLevels);
    },
    // Does one of the bar's parts have its label below the bar?
    hasNarrow(segments) {
      return segments.some((seg) => seg.narrow);
    },
    choose(b, side) {
      this.$set(this.choices[b], this.current[b], side);
    },
    // Time (ms) from the start of the screen until "Next" revealed the pairs.
    revealPairs(b) {
      this.$set(this.readingTime, b, Date.now() - this.$magpie.responseTimeStart);
      this.$set(this.showPairs, b, true);
      this.pairStart = Date.now();
    },
    // Record the time for the current pair, then show the next one
    // (or save the block after the last pair).
    nextPair(b) {
      const i = this.current[b];
      this.$set(this.choiceTime[b], i, Date.now() - this.pairStart);
      if (i < this.trial.blocks[b].pairs.length - 1) {
        this.$set(this.current, b, i + 1);
        this.pairStart = Date.now();
      } else {
        this.saveChoices(b);
      }
    },
    // One row per pair (long format). responseTime is the total time on the
    // screen (reading + choosing) and is identical for all rows of a block.
    saveChoices(b) {
      const block = this.trial.blocks[b];
      block.pairs.forEach((pair, i) => {
        const side = this.choices[b][i];
        this.$magpie.addTrialData({
          phase: 'choice',
          block: b + 1,
          vignette: block.vignette,
          type: block.type,
          variant: block.variant,
          probabilities: block.probabilities,
          position: i + 1,
          left_id: pair.left.id,
          left_polarity: pair.left.polarity,
          left_cells: pair.left.cells,
          left_statement: pair.left.statement,
          right_id: pair.right.id,
          right_polarity: pair.right.polarity,
          right_cells: pair.right.cells,
          right_statement: pair.right.statement,
          chosen_side: side,
          chosen_id: pair[side].id,
          rejected_id: pair[side === 'left' ? 'right' : 'left'].id,
          reading_time: this.readingTime[b],
          choice_time: this.choiceTime[b][i]
        });
      });
      this.$magpie.nextScreen();
    },
    saveComprehension(b) {
      const block = this.trial.blocks[b];
      this.$magpie.addTrialData({
        phase: 'comprehension',
        block: b + 1,
        vignette: block.vignette,
        type: block.type,
        variant: block.variant,
        options: block.comprehensionOptions.join('|'),
        response: this.compResponse[b],
        correct: this.compResponse[b] === block.comprehension.correct
      });
      this.$magpie.nextScreen();
    }
  }
};
</script>

<style>
.text-block {
  max-width: 700px;
  margin: 0 auto;
  text-align: left;
}

.pair {
  display: flex;
  gap: 16px;
  margin: 24px 0 12px;
}

.choice {
  flex: 1 1 0;
  display: flex;
  align-items: center;
  justify-content: center;
  padding: 16px;
  border: 2px solid #b8b8b8;
  border-radius: 6px;
  font-weight: bold;
  text-align: center;
  cursor: pointer;
}

.choice:hover,
.choice:focus {
  border-color: #666;
  outline: none;
}

.choice.chosen {
  border-color: #333;
  background: #f0f0f0;
  box-shadow: 0 0 0 1px #333;
}

.debug-info {
  max-width: 700px;
  margin: 24px auto;
  padding: 8px 12px;
  border: 1px dashed #c00;
  color: #c00;
  font-family: monospace;
  font-size: 0.85em;
  text-align: left;
}

.hint {
  color: #888;
  font-size: 0.9em;
}

/* images side by side, centred; size set per use via --img-height */
.img-row {
  display: flex;
  justify-content: center;
  align-items: flex-end;
  gap: 32px;
  margin: 16px auto;
}

.img-row img {
  height: var(--img-height, 200px);
  width: auto;
}

/* findings: one block per intervention: manipulation above a
   horizontal bar split into effect present (left, dark) | absent (right, light).
   Greys only, so the bars do not compete with the manipulation colours. */
.findings {
  --bar-height: 28px;
  --icon-height: 24px;
  --icon-max-width: 31px; /* must fit a 5% part (35px of the 700px bar) */
  margin: 12px 0;
}

/* no lines between rows: the space separates them */
.finding {
  padding: 4px 0;
}

.finding-head {
  display: flex;
  justify-content: space-between;
  align-items: baseline;
  gap: 24px;
  margin-bottom: 6px;
}

.finding-head .pct {
  white-space: nowrap;
}

.bar {
  display: flex;
  height: var(--bar-height);
  box-sizing: border-box;
  border: 1px solid #888;
  border-radius: 4px;
}

.bar-part {
  position: relative;
  display: flex;
  align-items: center;
  justify-content: center;
  gap: 6px;
  box-sizing: border-box;
  min-width: 0;
}

/* round the outer corners inside the bar's border (4px radius - 1px border);
   no overflow: hidden on .bar, as that would cut off the labels below it */
.bar-part:first-child {
  border-top-left-radius: 3px;
  border-bottom-left-radius: 3px;
}

.bar-part:last-child {
  border-top-right-radius: 3px;
  border-bottom-right-radius: 3px;
}

.bar-present {
  background: #b8b8b8;
}

.bar-absent {
  background: #fafafa;
}

.bar-part img {
  flex: none;
  width: auto;
  height: auto;
  max-width: var(--icon-max-width);
  max-height: var(--icon-height);
}

.bar-label {
  color: #333;
  font-size: 15px;
  font-weight: bold;
  line-height: 20px;
  white-space: nowrap;
}

/* narrow part: label below the bar, flush with the bar's outer edge
   (centred, it would stick out of the report at 5%) */
.bar-part.narrow .bar-label {
  position: absolute;
  top: 100%;
  margin-top: 2px;
}

.bar-present.narrow .bar-label {
  left: 0;
}

.bar-absent.narrow .bar-label {
  right: 0;
}

/* if any bar in a group has a label below it, all its rows get the room for one,
   so that the rows are evenly spaced */
.findings.labels-below .bar {
  margin-bottom: 22px;
}

/* starts the results by condition: bold, with extra space above */
.results-intro {
  margin: 36px 0 0;
  font-weight: bold;
}

/* overall label and bar (all conditions together): purple, to set them apart from the grey
   condition bars and from the four manipulation colours */
.overall-label {
  color: #5f4b8b;
  font-weight: bold;
}

.bar-overall {
  border-color: #7d6ba8;
}

.bar-overall .bar-present {
  background: #b5a4dc;
}

.bar-overall .bar-absent {
  background: #faf8fe;
}

:root {
  --manip-1: #4477AA;
  --manip-2: #CCBB44;
  --manip-3: #228833;
  --manip-4: #EE6677;
}

.manip {
  font-weight: bold;
}

.manip-1 { color: var(--manip-1); }
.manip-2 { color: var(--manip-2); }
.manip-3 { color: var(--manip-3); }
.manip-4 { color: var(--manip-4); }
</style>
