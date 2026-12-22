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
       The following page displays the results published in their report, followed by several statements which you will rate.
      </p>
    </InstructionScreen>

    <Screen :key="'rating-' + b" label="rating">
      <Slide>
        <h1>{{ block.vignette }}</h1>

        <div class="text-block">
          <p>
            The scientists conducted controlled experiments that involved <span v-html="hl(block.description, block)" />
            {{ block.nature }} The results they published are as follows:</p>
          <div class="report">
          <h2 class="report-title">Report</h2>

          <ul class="report-points">
            <li>A total of {{ block.rows.length * iconsPerRow }} {{ block.vignette }} {{ block.subjectPlural }} were tested, {{ iconsPerRow }} under each of the four {{ block.type === '2V' ? 'combinations of conditions' : 'conditions' }}.</li>
            <li>Across all conditions, <strong>{{ block.averagePct }}%</strong> of the {{ block.vignette }} {{ block.subjectPlural }} {{ block.outcome }}.</li>
          </ul>
          <h3 class="report-subtitle">Results by condition</h3>
          <div class="findings">
            <div v-for="(row, i) in block.rows" :key="i" class="finding">
              <div class="finding-head">
                <span class="manipulation" v-html="hl(row.manipulation, block)" />
                <span class="pct"><strong>{{ row.pct }}%</strong> {{ block.outcome }}</span>
              </div>
              <div class="icon-line">
                <span class="icon-label">{{ block.labels.present }}</span>
                <img v-for="k in row.nPresent" :key="'p' + k" :src="block.images.miniPresent">
              </div>
              <div class="icon-line">
                <span class="icon-label">{{ block.labels.absent }}</span>
                <img v-for="k in iconsPerRow - row.nPresent" :key="'a' + k" :src="block.images.miniAbsent">
              </div>
            </div>
          </div>
          </div>
        </div>

        <button v-if="!showRatings[b]" @click="revealRatings(b)">Next</button>

        <template v-else>
          <div class="text-block">
            <p>
              On a scale of 1 (very bad) to 7 (very good), please rate how good
              it would be to include each of the following statements in your
              summary of the findings of this report. You may include as many
              statements as you like in your summary. The statements are shown one at a time.
            </p>

            <div v-for="s in [block.statements[current[b]]]" :key="s.id" class="item">
              <p class="hint">Statement {{ current[b] + 1 }} of {{ block.statements.length }}</p>
              <p class="statement" v-html="hl(s.statement, block)" />
              <RatingInput
                left="very bad"
                right="very good"
                :response.sync="ratings[b][s.id]"
              />
            </div>
          </div>

          <button
            v-if="currentRated(b)"
            @click="nextStatement(b)"
          >Next</button>
          <p v-else class="hint">
            Please respond to the statement to continue.
          </p>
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

// Number of icons per intervention in the findings (split over the with/without lines)
const ICONS_PER_ROW = 20;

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

function pluralize(noun) {
  return /(s|x|z|ch|sh)$/.test(noun) ? noun + 'es' : noun + 's';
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
    images: vignetteImages(vignette),
    comprehension: comp,
    // answer options in random order (shuffled once, so stable across re-renders)
    comprehensionOptions: _.shuffle(
      [1, 2, 3, 4].map((k) => comp[`option_${k}`])
    ),
    probabilities: pcts.join('|'),
    // plural of the subject noun ("mushrooms", "particles") for running text
    subjectPlural: pluralize(comp.subject),
    // mean outcome frequency across the four conditions (equal n per condition),
    // rounded to at most one decimal
    averagePct: Math.round((pcts.reduce((a, p) => a + Number(p), 0) / pcts.length) * 10) / 10,
    description: vig.description,
    // "In nature, ..." sentence: base rates of the four conditions (equal)
    nature: vig.nature,
    // short outcome phrase shown after the percentage, e.g. "develop blue wings"
    outcome: vig.outcome,
    // short labels in front of the two icon lines, e.g. "lost legs" / "kept legs"
    labels: { present: vig.label_present, absent: vig.label_absent },
    // terms to colour in description, findings and statements: one array of
    // alternative wordings per value (index = colour - 1)
    highlightLevels: (vig.highlight || '')
      .split('|')
      .filter(Boolean)
      .map((lvl) => lvl.split(';')),
    // table rows: manipulation label (manipulation_k column) + number of icons
    // (out of ICONS_PER_ROW) showing the effect
    rows: pcts.map((p, i) => ({
      manipulation: vig[`manipulation_${i + 1}`],
      pct: p,
      nPresent: Math.round((p / 100) * ICONS_PER_ROW)
    })),
    // statements in random order
    statements: _.shuffle(blockStatements)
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
// (indexes the rating state)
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
  data() {
    return {
      trial,
      iconsPerRow: ICONS_PER_ROW,
      // one entry per block (index = presentation order)
      ratings: trial.blocks.map((bl) =>
        Object.fromEntries(bl.statements.map((s) => [s.id, null]))
      ),
      showRatings: trial.blocks.map(() => false),
      // index of the statement currently shown, per block
      current: trial.blocks.map(() => 0),
      // per block: statement id -> ms from showing the statement to clicking "Next"
      statementTime: trial.blocks.map(() => ({})),
      statementStart: null,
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
    currentRated(b) {
      const s = this.trial.blocks[b].statements[this.current[b]];
      return this.ratings[b][s.id] !== null;
    },
    // Time (ms) from the start of the rating screen until "Next" revealed the ratings.
    revealRatings(b) {
      this.$set(this.readingTime, b, Date.now() - this.$magpie.responseTimeStart);
      this.$set(this.showRatings, b, true);
      this.statementStart = Date.now();
    },
    // Record the time for the current statement, then show the next one
    // (or save the block after the last statement).
    nextStatement(b) {
      const statements = this.trial.blocks[b].statements;
      const s = statements[this.current[b]];
      this.$set(this.statementTime[b], s.id, Date.now() - this.statementStart);
      if (this.current[b] < statements.length - 1) {
        this.$set(this.current, b, this.current[b] + 1);
        this.statementStart = Date.now();
      } else {
        this.saveRatings(b);
      }
    },
    // One row per statement (long format). responseTime is the total time on the
    // rating screen (reading + rating) and is identical for all rows of a block.
    saveRatings(b) {
      const block = this.trial.blocks[b];
      block.statements.forEach((s, i) => {
        this.$magpie.addTrialData({
          phase: 'rating',
          block: b + 1,
          vignette: block.vignette,
          type: block.type,
          variant: block.variant,
          probabilities: block.probabilities,
          position: i + 1,
          statement_id: s.id,
          polarity: s.polarity,
          cells: s.cells,
          statement: s.statement,
          // RatingInput returns 1..7; recode to the original -3..3 scale
          rating_raw: this.ratings[b][s.id],
          rating: this.ratings[b][s.id] - 4,
          reading_time: this.readingTime[b],
          statement_time: this.statementTime[b][s.id]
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

.item {
  margin: 24px 0;
  text-align: center;
}

.statement {
  font-weight: bold;
  margin-bottom: 0;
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

/* report shown as a document page: border, paper background, soft shadow.
   Negative side margins = padding, so the content keeps the full 700px width
   (label + 20 icons must still fit). */
.report {
  margin: 0 -32px;
  padding: 20px 32px 12px;
  background: #fff;
  border: 1px solid #ccc;
  border-radius: 2px;
  box-shadow: 0 2px 8px rgba(0, 0, 0, 0.12);
}

.report-points {
  margin: 12px 0 0;
  padding-left: 1.2em;
}

.report-points li {
  margin: 6px 0;
}

/* small section heading that introduces the findings table */
.report-subtitle {
  margin: 20px 0 0;
  padding-bottom: 6px;
  font-size: 1em;
  text-align: left;
  border-bottom: 1px solid #ddd;
}

.report-title {
  text-align: left;
  margin-top: 0;
  padding-bottom: 8px;
  border-bottom: 1px solid #ddd;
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

/* findings: one block per intervention with three lines:
   manipulation + "NN% outcome" | icons with the effect | icons without it.
   Icons are left-aligned at a fixed size, so line length is proportional to the count.
   --icon-size + --label-width: label + 20 icons must fit the 700px text block. */
.findings {
  --icon-size: 28px;
  --label-width: 100px;
  margin: 12px 0;
}

.finding {
  padding: 10px 0;
  border-bottom: 1px solid #ddd;
}

.finding:last-child {
  border-bottom: none;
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

/* min-height keeps an empty line (0 or 100%) from collapsing */
.icon-line {
  display: flex;
  flex-wrap: nowrap;
  align-items: center;
  min-height: var(--icon-size);
}

/* grey tag in front of each icon line, fixed width so icons line up */
.icon-label {
  flex: 0 0 var(--label-width);
  box-sizing: border-box;
  margin-right: 8px;
  padding: 2px 6px;
  background: #eee;
  color: #666;
  border-radius: 3px;
  font-size: 12px;
  text-align: center;
  white-space: nowrap;
}

.icon-line img {
  width: var(--icon-size);
  height: var(--icon-size);
  object-fit: contain;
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
