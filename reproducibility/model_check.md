# 合成数据模型回归测试

在锁定的 Python 计算环境执行以下命令。

    python -B -m pytest -p no:cacheprovider -q tests/test_repro_model.py tests/test_repro_plots.py

测试在临时目录生成 20 份人工样本的注释与质控表，分别以两个进程和不同初始随机状态执行分类。对比交叉验证摘要、预测表与 SHAP 图，同时检查 PDF、SVG 的时间元数据及图件绘制后随机状态的恢复。缺少可选依赖 SHAP 时，对应测试会跳过。

这里验证实现的稳定性。真实队列的样本独立性、模型校准及外部验证仍须单独评估。
