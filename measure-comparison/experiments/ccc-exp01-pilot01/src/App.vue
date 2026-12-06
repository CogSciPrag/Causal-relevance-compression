<template>
  <Experiment title="Summarizing scientific findings">

    <InstructionScreen title="Instructions">
      <p>
        For this research study you will be asked to consider a scenario and indicate how you would respond.
        </p>
        <p>
        Please read the information carefully – your responses are crucial for our research!
      </p>

      <!-- Debug helper: sampled condition (only shown in magpie debug mode) -->
      <div v-if="$magpie.debug" class="debug-info">
        <strong>DEBUG – sampled condition</strong><br>
        vignette: {{ trial.vignette }}<br>
        order: {{ trial.order }}<br>
        <span v-for="(block, b) in trial.blocks" :key="b">
          screen {{ b + 1 }}: {{ block.type }}-{{ block.variant }}
          (p = {{ block.probabilities }})<br>
        </span>
      </div>
    </InstructionScreen>

    <InstructionScreen title="Instructions">
        <p>
          ?TODO: ILLUSTRATTION
        </p>
      <p>
        Suppose that you are asked to briefly summarize the findings of a scientific report on {{ trial.introduction }}
        </p>
       <p>
        On the following pages you'll see results of two kinds of experiment from the report, each followed by several statements which you will rate.
      </p>
    </InstructionScreen>

    <!-- Two rating screens (1V and 2V), order randomised per participant -->
    <Screen v-for="(block, b) in trial.blocks" :key="'rating-' + b" label="rating">
      <Slide>
        <p>
          TODO?: INSERT IMG OF DROL/BRICOFLY/CHAPGITE
        </p>
        <div class="text-block">
          {{ b === 0 ? 'First' : 'Second' }}, the report describes the outcomes of controlled experiments that involve {{ block.description }}
            <br><br>The precise findings of the report are as follows:
          <ul>
            <li v-for="(f, i) in block.findings" :key="i">{{ f }}</li>
          </ul>
        </div>

        <button v-if="!showRatings[b]" @click="revealRatings(b)">Next</button>

        <template v-else>
          <div class="text-block">
            <p>
              On a scale of 1 (very bad) to 7 (very good), please rate how good
              it would be to include each of the following statements in your
              summary of the findings for this part of this report. You may include as many
              statements as you like in your summary.
            </p>

            <div v-for="s in block.statements" :key="s.id" class="item">
              <p class="statement">{{ s.statement }}</p>
              <RatingInput
                left="very bad"
                right="very good"
                :response.sync="ratings[b][s.id]"
              />
            </div>
          </div>
          <!-- visibility (not v-if) keeps the layout fixed -->
          <p class="hint" :style="{ visibility: allRated(b) ? 'hidden' : 'visible' }">
            Please respond to every statement to continue.
          </p>
          <button
            :disabled="!allRated(b)"
            :style="{ visibility: allRated(b) ? 'visible' : 'hidden' }"
            @click="saveRatings(b)"
          >Next</button>
        </template>
      </Slide>
    </Screen>

    <!-- 3. Comprehension check (forced response, fixed option order) -->
    <Screen label="comprehension">
      <Slide>
        <div class="text-block">
          <p>What is the name of the {{ trial.comprehension.subject}} studied in the report you were asked to summarize on the previous page? </p>
          <MultipleChoiceInput
            :options="[
              trial.comprehension.option_1,
              trial.comprehension.option_2,
              trial.comprehension.option_3,
              trial.comprehension.option_4
            ]"
            :response.sync="compResponse"
          />
        </div>
        <button
          :disabled="compResponse === null"
          :style="{ visibility: compResponse === null ? 'hidden' : 'visible' }"
          @click="saveComprehension"
        >Next</button>
      </Slide>
    </Screen>

    <!-- 4. Standard magpie post-test questionnaire (age, gender, education, languages, comments) -->
    <PostTestScreen />

    <SubmitResultsScreen />
  </Experiment>
</template>

<script>
import _ from 'lodash';
// Stimulus texts:
//   vignettes.csv      vignette x type (1V/2V): introduction, description, 4 findings ("{p}" = percentage)
//   probabilities.csv  type x variant (A/B): percentages p1..p4 for findings 1..4
//   statements.csv     vignette x type x variant: statements to rate
//                      item     = ID within type x variant, identical across vignettes (pmi, pow, f1-f3)
//                      polarity = cause / prevent
//                      cells    = findings cells (1-4) covered by the antecedent, e.g. 1-2-3
//                      form     = logical form (1V: 1|2; 2V: A1|B1, A2&B2; A/B = 1st/2nd
//                                 variable, 1/2 = its 1st/2nd level in findings order)
//   comprehension.csv  vignette: question, 4 options, correct answer
import vignettes from './trials/vignettes.csv';
import probabilities from './trials/probabilities.csv';
import statements from './trials/statements.csv';
import comprehension from './trials/comprehension.csv';

// Between-subjects: vignette. Within-subjects: type (1V and 2V), shown in random
// order; the probability variant is drawn independently for each type.
// All factors are drawn uniformly at random; balancing across participants is not
// done client-side.
const vignette = _.sample(_.uniq(vignettes.map((r) => r.vignette)));

function makeBlock(type) {
  const vig = vignettes.find((r) => r.vignette === vignette && r.type === type);
  if (!vig) {
    throw new Error(`No row in vignettes.csv for vignette=${vignette}, type=${type}`);
  }
  const probs = _.sample(probabilities.filter((r) => r.type === type));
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
    type,
    variant: probs.variant,
    probabilities: pcts.join('|'),
    description: vig.description,
    findings: [vig.finding_1, vig.finding_2, vig.finding_3, vig.finding_4].map(
      (f, i) => f.replace('{p}', pcts[i])
    ),
    // statements in random order
    statements: _.shuffle(blockStatements)
  };
}

const blocks = _.shuffle(['1V', '2V']).map(makeBlock);
const byType = _.keyBy(blocks, 'type');

const trial = {
  vignette,
  order: blocks.map((bl) => bl.type).join('-'),
  group: `1V_${byType['1V'].variant}-2V_${byType['2V'].variant}`,
  introduction: vignettes.find((r) => r.vignette === vignette).introduction,
  blocks,
  comprehension: comprehension.find((r) => r.vignette === vignette)
};

export default {
  name: 'App',
  data() {
    return {
      trial,
      // one entry per block (index = presentation order)
      ratings: trial.blocks.map((bl) =>
        Object.fromEntries(bl.statements.map((s) => [s.id, null]))
      ),
      showRatings: trial.blocks.map(() => false),
      readingTime: trial.blocks.map(() => null),
      compResponse: null
    };
  },
  computed: {
    // Expose lodash to template code
    _() {
      return _;
    }
  },
  created() {
    // Condition info is attached to every row of the results.
    this.$magpie.addExpData({
      vignette: trial.vignette,
      order: trial.order,
      group: trial.group
    });
  },
  methods: {
    allRated(b) {
      return Object.values(this.ratings[b]).every((r) => r !== null);
    },
    // Time (ms) from the start of the rating screen until "Next" revealed the ratings.
    revealRatings(b) {
      this.$set(this.readingTime, b, Date.now() - this.$magpie.responseTimeStart);
      this.$set(this.showRatings, b, true);
    },
    // One row per statement (long format). responseTime is the total time on the
    // rating screen (reading + rating) and is identical for all rows of a block.
    saveRatings(b) {
      const block = this.trial.blocks[b];
      block.statements.forEach((s, i) => {
        this.$magpie.addTrialData({
          phase: 'rating',
          block: b + 1,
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
          reading_time: this.readingTime[b]
        });
      });
      this.$magpie.nextScreen();
    },
    saveComprehension() {
      this.$magpie.addTrialData({
        phase: 'comprehension',
        response: this.compResponse,
        correct: this.compResponse === this.trial.comprehension.correct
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

.text-block li {
  margin-bottom: 4px;
}

.item {
  margin: 24px 0;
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

.hint {
  color: #888;
  font-size: 0.9em;
}

</style>
