# Data

Place the GSM8K JSONL files here:

  gsm8k_train.jsonl   screening split (Phases 0 and 3)
  gsm8k_test.jsonl    validation split (Phase 5)

Both are from https://github.com/openai/grade-school-math (MIT). They are not
vendored in this repository. If absent, `casestudy.gsm8k.load_problems` falls
back to `datasets.load_dataset("openai/gsm8k", "main", split=...)` for the SAME
split, never the other one.
