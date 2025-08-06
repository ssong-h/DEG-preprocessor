# server.py

from fastmcp import FastMCP
from rdkit import Chem
import pandas as pd
import os
from typing import Optional

mcp = FastMCP("DEG Preprocessor")

# gene_name.csv 파일을 미리 로드
GENE_NAMES_FILE = os.path.join(os.path.dirname(__file__), 'gene_name.csv')
try:
    gene_names_df = pd.read_csv(GENE_NAMES_FILE)
    REFERENCE_GENES = set(gene_names_df['gene_name'].tolist())
    print(f"총 {len(REFERENCE_GENES)}개의 reference gene이 로드되었습니다.")
except Exception as e:
    print(f"gene_name.csv 파일을 로드할 수 없습니다: {e}")
    REFERENCE_GENES = set()

@mcp.tool()
def process_deg_data(deg_data_path: str, output_path: Optional[str] = None):
    """
    DEG 데이터를 처리하여 reference gene list에 맞춰 정규화합니다.
    
    Args:
        deg_data_path: 입력 DEG 데이터 파일 경로 (CSV 또는 TSV)
        output_path: 출력 파일 경로 (기본값: 입력파일명_processed.csv)
    
    Returns:
        처리 결과 메시지와 저장된 파일 경로
    """
    try:
        # 입력 파일 읽기
        if deg_data_path.endswith('.tsv'):
            deg_df = pd.read_csv(deg_data_path, sep='\t')
        else:
            deg_df = pd.read_csv(deg_data_path)
        
        # gene_name 열이 있는지 확인
        if 'gene_name' not in deg_df.columns:
            # 첫 번째 열을 gene_name으로 가정
            deg_df.rename(columns={deg_df.columns[0]: 'gene_name'}, inplace=True)
        
        # 출력 경로 설정
        if output_path is None:
            base_name = os.path.splitext(deg_data_path)[0]
            output_path = f"{base_name}_processed.csv"
        
        # reference genes에 대한 빈 DataFrame 생성
        result_df = pd.DataFrame({'gene_name': list(REFERENCE_GENES)})
        
        # 입력 데이터의 다른 열들을 0으로 초기화
        other_columns = [col for col in deg_df.columns if col != 'gene_name']
        for col in other_columns:
            result_df[col] = 0.0
        
        # 입력 데이터에서 매칭되는 gene들의 값을 업데이트
        for _, row in deg_df.iterrows():
            gene = row['gene_name']
            if gene in REFERENCE_GENES:
                # result_df에서 해당 gene의 행을 찾아서 값 업데이트
                mask = result_df['gene_name'] == gene
                for col in other_columns:
                    if col in row:
                        result_df.loc[mask, col] = row[col]
        
        # gene_name으로 정렬
        result_df = result_df.sort_values('gene_name').reset_index(drop=True)
        
        # CSV로 저장
        result_df.to_csv(output_path, index=False)
        
        # 통계 정보
        input_genes = set(deg_df['gene_name'].tolist())
        matched_genes = input_genes.intersection(REFERENCE_GENES)
        missing_genes = input_genes - REFERENCE_GENES
        
        result_message = f"""
처리 완료!
- 입력 gene 수: {len(input_genes)}
- 매칭된 gene 수: {len(matched_genes)}
- reference에 없는 gene 수: {len(missing_genes)}
- 출력 파일: {output_path}
- 총 출력 gene 수: {len(result_df)}
        """
        
        return result_message.strip()
        
    except Exception as e:
        return f"처리 중 오류가 발생했습니다: {str(e)}"

if __name__ == "__main__":
    mcp.run()