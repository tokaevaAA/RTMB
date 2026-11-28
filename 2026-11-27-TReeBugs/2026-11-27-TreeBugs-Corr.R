#install.packages("TreeBUGS")

install.packages("rjags")
library(rjags)

# 1. Загрузка пакета
library(TreeBUGS)

# 2. Получение пути к встроенному файлу модели 2HTSM
# system.file автоматически находит файл .eqn в пакете, не нужно создавать его вручную
EQNfile <- system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")

# 3. Извлечение данных условия "encoding" из встроенного набора данных arnold2013
# select = -(1:4) означает удаление первых 4 столбцов (обычно это служебная информация, такая как id), оставляя только частоты категорий
d.enc <- subset(arnold2013, group == "encoding", select = -(1:4))

# 4. Подгонка модели латентной черты (latent-trait MPT)
# n.thin = 5: прореживание (сохранять одну выборку каждые 5)
# restrictions: ограничения равенства параметров (D1=D2=D3 и т.д. соответствуют настройкам в статье)
fit <- traitMPT(
  EQNfile, 
  data = d.enc, 
  n.thin = 5,
  restrictions = list("D1=D2=D3", "d1=d2", "a=g")
)

# 5. Просмотр сводных результатов (оценки параметров и т.д.)
summary(fit)

plot(fit, parameter = "mean", type = "default")



