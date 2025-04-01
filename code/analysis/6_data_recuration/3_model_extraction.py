import pandas as pd
import random
from openai import OpenAI
import os
import textwrap
from dotenv import load_dotenv
from tqdm import tqdm
from datetime import datetime


today_date = datetime.today().strftime("%y%m%d")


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

def generate_summary(description):

    task0 = [
        {"role": "user", "content": f"Read following descriptions and answer user's questions. Here is the descriptions: {description}"},
        {"role": "assistant", "content": "I'm, ready"}
    ]

    task1 = [
    {"role": "user", "content": "Which brain region the biological sample came from? Provide only the unique region, like 'Cortex'. If it came from more than one region, like cortex and hippocampus, provide like 'Cortex;Hippocampus'. If it is ambiguous, like brain, provide 'unknown'"}
    ]

    task2 = [
        {"role": "user", "content": "The single cell/nucleus sample was prepared using 10X Genomics platform or Chromium system? Without any rationale, provide only the results . If so and it is single cell, provide '10X;sc' or if it is single nucleus, provide '10X;sn'. Otherwise, provide different method described, like 'unknown', 'ATAC-seq', 'Smart-seq', 'bulk-RNA-seq', 'Drop-seq', etc"}
    ]

    task3 = [
        {"role": "user", "content": "Extract sex (Female/Male/Mix/Unknown), age (with unit, like 2-months, 3-weeks, unknown), genotype (like C57BL6J, 5xFAD, unknown), treatment (like Tamoxifen, Alcohol, Water restriction, unknown), and experimental model (like WT, Alzheimer's disease, Alcohol, unknown). Without any rationale, provide the information like 'Sex: Mix; Age: 2-months; Treatment: unknown; Model: WT'"}
    ]

    answer1 = get_answer(task0, task1)
    answer2 = get_answer(task0, task2)
    
    answer3 = get_answer(task0, task3)
    extracted_values = [item.split(": ", 1)[1] if ": " in item else "" for item in answer3.split("; ")]
    
    result = {
        "Region": answer1,
        "Preparation": answer2,
        "Sex": extracted_values[0],
        "Age": extracted_values[1],
        "Genotype": extracted_values[2],
        "Treatment": extracted_values[3],
        "Model": extracted_values[4]
    }


    return pd.DataFrame([result])


def make_metadata_df(df):
    df_test = df.iloc[:, 2:8]
    df_test = df_test.astype(str).replace('nan', '')
    df_test = df_test.apply(lambda x: '\n '.join(filter(None, x)), axis=1)

    output = None  # Initialize output as None
    error_indices = []  # List to store indices where an error occurs

    for i in tqdm(range(len(df_test)), desc="Processing rows", unit="row"):
        try:
            result = generate_summary(df_test.iloc[i])  # Your function that may raise an error
            result = pd.concat([df.iloc[i:(i+1), 0:2].reset_index(drop=True), result.reset_index(drop=True)], axis=1)

            if output is None:
                output = result.copy()
            else:
                output = pd.concat([output, result], axis = 0)

        except Exception as e:
            error_gsm = df.iloc[i, 0]
            error_indices.append(error_gsm)  # Store index where an error occurred
            print(f"Error at index {error_gsm}: {e}")  # Optional: Print error message for debugging

        if (i % 500 == 0) and (i > 0):
            output.to_csv("/home/iharuto/Projects/Brain_Blast/report/250228~250314/data/tmp_summary_metadata_1.csv")
            pd.DataFrame(error_indices).to_csv("/home/iharuto/Projects/Brain_Blast/report/250228~250314/data/tmp_error_gsms_1.csv")

    return output, error_indices


# import OpenAI API key
load_dotenv()

api_key = os.getenv('OPENAI_API_KEY')
client = OpenAI(api_key=api_key)


df = pd.read_csv("/home/iharuto/Projects/Brain_Blast/data/original_data/6_dataset_curation/2_filtered_GSM.csv")

output, error_gsms = make_metadata_df(df)


output.to_csv(f"/home/iharuto/Projects/Brain_Blast/report/250228~250314/data/3_{today_date}_summary_metadata_without_error.csv")
pd.DataFrame(error_gsms).to_csv(f"/home/iharuto/Projects/Brain_Blast/report/250228~250314/data/3_{today_date}_error_gsms.csv")


