<template>
  <Experiment title="Summarizing scientific findings">

    <InstructionScreen title="Instructions">
      <p>
        For this research study you will be asked to consider various scenarios and indicate how you would respond.
        </p>
        <p>
        Please read the information carefully – your responses are crucial for our research!
      </p>

      <div v-if="$magpie.debug" class="debug-info">
        <strong>DEBUG – sampled condition</strong><br>
        <span v-for="block in trial.blocks" :key="block.index">
          screen {{ block.index + 1 }}: {{ block.vignette }} {{ block.type }}-{{ block.variant }}
          (p = {{ block.probabilities }})<br>
        </span>
      </div>
    </InstructionScreen>

    <template v-for="(part, pi) in trial.parts">
    <InstructionScreen :key="'intro-' + pi" title="Instructions">

      <p>
        {{ pi === 0 ? 'Suppose' : 'Now suppose' }} that you are asked to briefly summarize the findings of {{ pi === 0 ? 'a' : 'another' }} scientific report on {{ part.introduction }}, as shown in the illustration on the right.
      </p>
      <div class="img-row" style="--img-height: 200px">
        <img :src="part.images.absent">
        <img :src="part.images.present">
      </div>
      <p>
       You'll see results from two experiments in the report, each followed by several statements which you will rate.
      </p>
    </InstructionScreen>

    <Screen v-for="(block, j) in part.blocks" :key="'rating-' + block.index" label="rating">
      <Slide>
        <h1>{{ part.vignette }} - Experiment {{ j + 1 }}</h1>

        <div class="text-block">
          {{ j === 0 ? 'First' : 'Second' }}, the report describes the outcomes of controlled experiments that involve <span v-html="hl(block.description, block)" />
            <br><br>The precise findings of the report are as follows:
          <table class="findings">
            <tbody>
              <tr v-for="(row, i) in block.rows" :key="i">
                <td class="manipulation" v-html="hl(row.manipulation, block)" />
                <td class="icons">
                  <img
                    v-for="k in iconsPerRow"
                    :key="k"
                    :src="k <= row.nPresent ? part.images.miniPresent : part.images.miniAbsent"
                  >
                </td>
                <td class="pct"><strong>{{ row.pct }}%</strong> {{ block.outcome }}</td>
              </tr>
            </tbody>
          </table>
        </div>

        <button v-if="!showRatings[block.index]" @click="revealRatings(block.index)">Next</button>

        <template v-else>
          <hr class="section-divider">
          <div class="text-block">
            <p>
              On a scale of 1 (very bad) to 7 (very good), please rate how good
              it would be to include each of the following statements in your
              summary of the findings for this part of this report. You may include as many
              statements as you like in your summary. The statements are shown one at a time.
            </p>

            <div v-for="s in [block.statements[current[block.index]]]" :key="s.id" class="item">
              <p class="hint">Statement {{ current[block.index] + 1 }} of {{ block.statements.length }}</p>
              <p class="statement" v-html="hl(s.statement, block)" />
              <RatingInput
                left="very bad"
                right="very good"
                :response.sync="ratings[block.index][s.id]"
              />
            </div>
          </div>

          <p class="hint" :style="{ visibility: currentRated(block.index) ? 'hidden' : 'visible' }">
            Please respond to the statement to continue.
          </p>
          <button
            :disabled="!currentRated(block.index)"
            :style="{ visibility: currentRated(block.index) ? 'visible' : 'hidden' }"
            @click="nextStatement(block.index)"
          >Next</button>
        </template>
      </Slide>
    </Screen>

    <Screen :key="'comprehension-' + pi" label="comprehension">
      <Slide>
        <div class="text-block">
          <p>What is the name of the {{ part.comprehension.subject }} studied in the report you were asked to summarize on the previous pages?</p>
          <MultipleChoiceInput
            :options="[
              part.comprehension.option_1,
              part.comprehension.option_2,
              part.comprehension.option_3,
              part.comprehension.option_4
            ]"
            :response="compResponse[pi]"
            @update:response="$set(compResponse, pi, $event)"
          />
        </div>
        <button
          :disabled="compResponse[pi] === null"
          :style="{ visibility: compResponse[pi] === null ? 'hidden' : 'visible' }"
          @click="saveComprehension(pi)"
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

// Design: two of the vignettes are sampled (random order); one gets probability
// variant A, the other variant B (random assignment). Each vignette shows both types
// (1V and 2V) in random order, so every participant sees 1V-A, 1V-B, 2V-A and 2V-B.
const sampledVignettes = _.sampleSize(_.uniq(vignettes.map((r) => r.vignette)), 2);
const sampledVariants = _.shuffle(['A', 'B']);

// Number of icons per row in the findings table
const ICONS_PER_ROW = 20;

// Colours every manipulation term: <span class="manip manip-k">, k = 1..4 = the value's
// position in the `highlight` column of vignettes.csv ("|" between values, ";" between
// alternative wordings of one value). Matching is case-insensitive and on whole words;
// longer terms are matched first, so "unshaken" is not coloured as "un" + "shaken".
// Text is HTML-escaped first.
function highlight(text, levels) {
  const escaped = _.escape(text);
  const colourOf = {};
  levels.forEach((terms, k) => terms.forEach((t) => (colourOf[t.toLowerCase()] = k + 1)));
  const terms = Object.keys(colourOf);
  if (!terms.length) return escaped;
  const pattern = _.sortBy(terms, (t) => -t.length).map(_.escapeRegExp).join('|');
  return escaped.replace(
    new RegExp(`\\b(${pattern})\\b`, 'gi'),
    (m) => `<span class="manip manip-${colourOf[m.toLowerCase()]}">${m}</span>`
  );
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
  const pcts = [probs.p1, probs.p2, probs.p3, probs.p4];

  // id = row order within this vignette x type x variant
  const blockStatements = statements
    .filter(
      (r) => r.vignette === vignette && r.type === type && r.variant === probs.variant
    )
    .map((r, i) => ({ ...r, id: i + 1 }));
  if (blockStatements.length === 0) {
    throw new Error(
      `No statements found in statements.csv for vignette=${vignette}, type=${type}, variant=${probs.variant}`
    );
  }

  return {
    vignette,
    type,
    variant: probs.variant,
    probabilities: pcts.join('|'),
    description: vig.description,
    // short outcome phrase shown after the percentage, e.g. "develop blue wings"
    outcome: vig.outcome,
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

// One part per sampled vignette, each with its 1V and 2V block in random order
const parts = sampledVignettes.map((vignette, pi) => ({
  vignette,
  variant: sampledVariants[pi],
  introduction: vignettes.find((r) => r.vignette === vignette).introduction,
  images: vignetteImages(vignette),
  comprehension: comprehension.find((r) => r.vignette === vignette),
  blocks: _.shuffle(['1V', '2V']).map((type) => makeBlock(vignette, type, sampledVariants[pi]))
}));

// All blocks in presentation order; block.index = global position (indexes the rating state)
const blocks = parts.flatMap((part) => part.blocks);
blocks.forEach((bl, i) => (bl.index = i));

const trial = {
  parts,
  blocks,
  // e.g. "Drol_A-Bricofly_B": vignettes in presentation order with their variant
  group: parts.map((part) => `${part.vignette}_${part.variant}`).join('-'),
  // e.g. "2V-1V-1V-2V": types in presentation order
  order: blocks.map((bl) => bl.type).join('-')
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
      // one comprehension response per part
      compResponse: trial.parts.map(() => null)
    };
  },
  created() {
    // Condition info is attached to every row of the results.
    this.$magpie.addExpData({
      vignette_1: trial.parts[0].vignette,
      vignette_2: trial.parts[1].vignette,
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
          item: s.item,
          polarity: s.polarity,
          cells: s.cells,
          form: s.form,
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
    saveComprehension(pi) {
      const part = this.trial.parts[pi];
      this.$magpie.addTrialData({
        phase: 'comprehension',
        vignette: part.vignette,
        response: this.compResponse[pi],
        correct: this.compResponse[pi] === part.comprehension.correct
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

.section-divider {
  width: 400px;
  height: 4px;
  margin: 28px auto;
  border: none;
  border-radius: 2px;
  background-color: #555;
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

/* findings table: manipulation | row of icons | percentage + outcome; icon size via --icon-size */
.findings {
  --icon-size: 42px;
  border-collapse: collapse;
  margin: 12px 0;
  width: 100%;
  table-layout: fixed;
}

.findings td {
  padding: 8px 10px;
  border-bottom: 1px solid #ddd;
  vertical-align: middle;
}

.findings tr:last-child td {
  border-bottom: none;
}

.findings .manipulation {
  width: 35%;
}

/* "30% develop blue wings": small, secondary to the icons */
.findings .pct {
  width: 22%;
  color: #666;
  font-size: 0.9em;
}

/* line-height 0: no gaps between wrapped icon lines */
.findings .icons {
  line-height: 0;
}

.findings .icons img {
  display: inline-block;
  vertical-align: middle;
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
