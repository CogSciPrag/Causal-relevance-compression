<template>
  <Experiment title="Summarizing scientific findings">
    <!-- 1. Instructions -->
    <InstructionScreen title="Instructions">
      For this research study you will be asked to consider a scenario and
      indicate how you would respond. Please read the information carefully -
      your responses are crucial for our research!
    </InstructionScreen>

    <!-- 2. Main rating task: vignette + 6 statements in random order -->
    <Screen label="rating">
      <Slide>
        <div class="text-block">
          <p>{{ trial.intro }}</p>
          <ul>
            <li v-for="(f, i) in trial.findings" :key="i">{{ f }}</li>
          </ul>
          <p>
            On a scale of -3 (very bad) to 3 (very good), please rate how good
            it would be to include each of the following statements in your
            summary of the findings of this report. You may include as many
            statements as you like in your summary.
          </p>

          <div v-for="s in trial.statements" :key="s.item" class="item">
            <p class="statement">{{ s.statement }}</p>
            <RatingInput
              left="Very Bad"
              right="Very Good"
              :response.sync="ratings[s.item]"
            />
          </div>
        </div>
        <p v-if="!allRated" class="hint">
          Please respond to every statement to continue.
        </p>
        <button :disabled="!allRated" @click="saveRatings">Next</button>
      </Slide>
    </Screen>

    <!-- 3. Comprehension check (forced response, fixed option order) -->
    <Screen label="comprehension">
      <Slide>
        <div class="text-block">
          <p>{{ trial.comprehension.question }}</p>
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
        <button :disabled="compResponse === null" @click="saveComprehension">
          Next
        </button>
      </Slide>
    </Screen>

    <!-- 4. Standard magpie post-test questionnaire (age, gender, education, languages, comments) -->
    <PostTestScreen />

    <SubmitResultsScreen />
  </Experiment>
</template>

<script>
import _ from 'lodash';
// Stimulus texts (transcribed from Kinney & Lombrozo 2024, Study 1 QSF):
//   vignettes.csv      vignette x measure: intro + 4 findings ("{p}" = loss-level percentage)
//   statements.csv     vignette x measure x item: statement to rate
//   comprehension.csv  vignette: question, 4 options, correct answer
import vignettes from './trials/vignettes.csv';
import statements from './trials/statements.csv';
import comprehension from './trials/comprehension.csv';

// Percentage in the first finding for each loss level.
const LOSS_LEVELS = { No_Loss: 70, Loss_1: 85, Loss_2: 98 };

// Between-subjects assignment: 3 vignettes x 2 measures (Prop, Stab) x 3 loss levels.
// In the original Qualtrics survey the vignette is drawn uniformly at random and the
// 6 groups (measure x loss) use Qualtrics' "evenly present" randomizer. Here all are
// drawn uniformly at random; balancing across participants is not done client-side.
const { vignette, measure } = _.sample(vignettes);
const lossLevel = _.sample(Object.keys(LOSS_LEVELS));
const pct = LOSS_LEVELS[lossLevel];
const vig = vignettes.find(
  (r) => r.vignette === vignette && r.measure === measure
);

const trial = {
  vignette,
  measure,
  loss_level: lossLevel,
  high_pct: pct,
  group: `${measure}_${lossLevel}`,
  intro: vig.intro,
  findings: [vig.finding_1, vig.finding_2, vig.finding_3, vig.finding_4].map(
    (f) => f.replace('{p}', pct)
  ),
  // 6 statements in random order
  statements: _.shuffle(
    statements.filter((r) => r.vignette === vignette && r.measure === measure)
  ),
  comprehension: comprehension.find((r) => r.vignette === vignette)
};

export default {
  name: 'App',
  data() {
    return {
      trial,
      ratings: Object.fromEntries(trial.statements.map((s) => [s.item, null])),
      compResponse: null
    };
  },
  computed: {
    // Expose lodash to template code
    _() {
      return _;
    },
    allRated() {
      return Object.values(this.ratings).every((r) => r !== null);
    }
  },
  created() {
    // Condition info is attached to every row of the results.
    this.$magpie.addExpData({
      vignette: trial.vignette,
      measure: trial.measure,
      loss_level: trial.loss_level,
      high_pct: trial.high_pct,
      group: trial.group
    });
  },
  methods: {
    // One row per statement (long format). responseTime is the time on the
    // rating screen and is identical for all 6 rows.
    saveRatings() {
      this.trial.statements.forEach((s, i) => {
        this.$magpie.addTrialData({
          phase: 'rating',
          position: i + 1,
          item: s.item,
          // Qualtrics export tag, e.g. D_PropCompGood70
          qualtrics_tag: `${vignette[0]}_${measure}${s.item}${pct}`,
          statement: s.statement,
          // RatingInput returns 1..7; recode to the original -3..3 scale
          rating_raw: this.ratings[s.item],
          rating: this.ratings[s.item] - 4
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

.hint {
  color: #888;
  font-size: 0.9em;
}

button {
  margin: 0 6px;
}
</style>
