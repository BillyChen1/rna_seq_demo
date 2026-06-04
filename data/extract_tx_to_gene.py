import csv

# 输入文件和输出文件路径
input_file = "gencode.vM36.annotation.gtf"  # 替换为你的输入文件路径
output_file = "tx2gene_grcm39.csv"  # 输出CSV文件路径

# 用于存储transcript_id到gene_id的映射关系
transcript_to_gene = {}

# 打开输入文件和输出文件
with open(input_file, "r") as infile, open(output_file, "w", newline="") as outfile:
    # 创建CSV写入器
    csv_writer = csv.writer(outfile)
    # 写入CSV文件的表头
    csv_writer.writerow(["tx_id", "gene_id"])

    # 逐行读取输入文件
    for line in infile:
        # 跳过注释行和空行
        if line.startswith("#") or not line.strip():
            continue

        # 分割每一行
        fields = line.strip().split("\t")
        # 提取attributes列
        attributes = fields[8]

        # 解析attributes字段
        attr_dict = {}
        for attr in attributes.split(";"):
            attr = attr.strip()
            if not attr:
                continue
            key, value = attr.split(" ", 1)  # 分割键值对
            attr_dict[key] = value.strip('"')  # 去除值的引号

        # 检查是否有gene_id和transcript_id
        if "gene_id" in attr_dict and "transcript_id" in attr_dict:
            gene_id = attr_dict["gene_id"]
            transcript_id = attr_dict["transcript_id"]

            # 如果transcript_id已经存在，则跳过（去重）
            if transcript_id not in transcript_to_gene:
                transcript_to_gene[transcript_id] = gene_id

# 将结果写入CSV文件
with open(output_file, "w", newline="") as outfile:
    # 创建CSV写入器
    csv_writer = csv.writer(outfile)
    # 写入CSV文件的表头
    csv_writer.writerow(["tx_id", "gene_id"])

    # 写入去重后的数据
    for transcript_id, gene_id in transcript_to_gene.items():
        csv_writer.writerow([transcript_id, gene_id])