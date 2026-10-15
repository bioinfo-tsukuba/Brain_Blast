import pandas as pd

def get_answer(task0, task):
    message = task0.copy()
    message.append(task[0])


    completion = client.chat.completions.create(
        model = "gpt-4o", 
        messages = message,
        temperature = 0
    )

    answer = completion.choices[0].message.content

    return answer


def process_df(df):
    df_test = df.iloc[:, [9, 11]]
    df_test = df_test.astype(str).replace('nan', '')
    df_test1 = df_test.apply(lambda x: '\n '.join(filter(None, x)), axis=1)

    df_test = df.iloc[:, [9, 11, 12, 13, 14]]
    df_test = df_test.astype(str).replace('nan', '')
    df_test2 = df_test.apply(lambda x: '\n '.join(filter(None, x)), axis=1)

    results = []

    for i in range(len(df_test2)):
        description1 = df_test1[i]
        description2 = df_test2[i]

        task1 = [
            {"role": "user", "content": f"Read following descriptions and answer user's questions. Here is the descriptions: {description1}"},
            {"role": "assistant", "content": "I'm, ready"}
        ]
        task2 = [
            {"role": "user", "content": f"Read following descriptions and answer user's questions. Here is the descriptions: {description2}"},
            {"role": "assistant", "content": "I'm, ready"}
        ]

        region_task = [
            {"role": "user", "content": "Which brain region the biological sample came from? Provide only the unique region, like ' cortex' including subregion if it's provided. If it came from more than one region, like cortex and hippocampus, provide like 'Cortex;Hippocampus'. If it is ambiguous, like brain, provide 'unknown'"}
        ]
        sex_task = [
            {"role": "user", "content": "Extract sex (Female/Male/Mix/Unknown). Without any rationale, provide the information like 'Male'"}
        ]
        age_task = [
            {"role": "user", "content": "Extract age (with unit, like 2-months, 3-weeks, unknown). Without any rationale, provide the information like '2-months'"}
        ]
        strain_task = [
            {"role": "user", "content": "Extract strain (like C57BL/6J, C57BL/6N, unknown). Without any rationale, provide the information like 'C57BL6J'"}
        ]

        genotype_treatment_task = [
            {"role": "user", "content": "Extract genotype (like WT, 5xFAD, unknown) and treatment (like Tamoxifen, Water restriction, unknown). Without any rationale, provide the information like 'Genotype: WT; Treatment: unknown'"}
        ]

        seq_task = [
            {"role": "user", "content": "Extract the sequencing strategy (like bulk-RNA-seq, ATAC-seq, sc/snRNA-seq, unknown), single-cell or single-nucleus RNA-seq (like sc, sn, unknown) and whether the sc/snRNA-seq sample comes from 10X Genomics/Chromium platform or not (like 10X, other, unknown). Without any rationale, provide the information like 'Strategy: sc/snRNA-seq; scsn: sc; Platform: 10X'"}
        ]


        region_answer = get_answer(task1, region_task)
        sex_answer = get_answer(task1, sex_task)
        age_answer = get_answer(task1, age_task)
        strain_answer = get_answer(task1, strain_task)

        seq_answer = get_answer(task2, seq_task)
        seq_answer = [item.split(": ", 1)[1] if ": " in item else "" for item in seq_answer.split("; ")]
        if len(seq_answer) != 3:
            seq_answer = ["", "", ""]

        genotype_treatment_answer = get_answer(task2, genotype_treatment_task)
        genotype_treatment_answer = [item.split(": ", 1)[1] if ": " in item else "" for item in genotype_treatment_answer.split("; ")]
        if len(genotype_treatment_answer) != 2:
            genotype_treatment_answer = ["", ""]

        description3 = "Strain: " + strain_answer + "; Genotype: " + genotype_treatment_answer[0] + "; Treatment: " + genotype_treatment_answer[1]
        task3 = [
            {"role": "user", "content": f"What is the mouse experimental model based on this: {description3} ?. Without any rationale, provide only a label like'WT', 'Obesity', 'Alzheimer's disease', 'High calory'"},
            {"role": "assistant", "content": "I'm, ready"}
        ]

        completion = client.chat.completions.create(
            model = "gpt-4o", 
            messages = task3,
            temperature = 0
        )
        model_answer = completion.choices[0].message.content


        result = {
            "GSE": df.iloc[i,0],
            "GSM": df.iloc[i,1],
            "Region": region_answer,
            "Sex": sex_answer,
            "Age": age_answer,
            "Strain": strain_answer,
            "Strategy": seq_answer[0],
            "scsn": seq_answer[1],
            "Platform": seq_answer[2],
            "Genotype": genotype_treatment_answer[0],
            "Treatment": genotype_treatment_answer[1],
            "Model": model_answer
        }

        results.append(result)

    print(df.iloc[i,0] + " done")

    return pd.DataFrame(results)