import pandas as pd
import random
from openai import OpenAI
import sys
import os
import textwrap
from dotenv import load_dotenv
from tqdm import tqdm
from datetime import datetime

# import OpenAI API key
load_dotenv()

api_key = os.getenv('OPENAI_API_KEY')
client = OpenAI(api_key=api_key)

# モジュールのパスを追加（絶対パスでも相対パスでもOK）
sys.path.append("/home/iharuto/Projects/Brain_Blast/code/function/1_dataset_curation")

from function_analysis import get_answer, process_df



# GSE = "GSE224759"
today_date = datetime.today().strftime("%y%m%d")

df = pd.read_csv(f"/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE/{GSE}.csv")

results = process_df(df[0:2])
results["Process_date"] = datetime.today().strftime("%y%m%d_%Hhour_%Mmin")
results.to_csv(f"/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_langc/{GSE}.csv")