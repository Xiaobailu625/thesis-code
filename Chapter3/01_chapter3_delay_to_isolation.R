library(ggplot2)
########Duration of I2###########
infectious_period<-7.68
fwl<-matrix(nrow = 100, ncol = 5)
for (m in c(10,30,50)) {
  
  for (workload in 1:100) {
    if (workload < m){
      fwl[workload,(m/10)]<-1
    }else if (((1.2^(workload/m))+0.5*(workload/m-1))<7.68){
      fwl[workload,(m/10)]<-(1.2^(workload/m))+0.5*(workload/m-1)
    }else{
      fwl[workload,(m/10)]<-infectious_period
    }
  }
  
}

fwl_plot<-cbind(c(fwl[,1], fwl[,3], fwl[,5]),
                rep(c("m=10","m=30","m=50"),each=100))
fwl_plot<-as.data.frame(fwl_plot)
colnames(fwl_plot)<-c("Duration", "Group")
fwl_plot$Duration<-as.numeric(fwl_plot$Duration)
fwl_plot$WL<-rep(1:100,3)
fwl_plot$Group<-factor(fwl_plot$Group,
                       labels = c("Low","Intermediate","High"))
str(fwl_plot)

ggplot(data=fwl_plot, aes(x=WL, y=Duration,color=Group))+
  geom_line(size = 1.1)+
  xlab(expression(paste("Daily required workload", (italic(W[R](t))))))+
  ylab("Delay-to-isolation (days)")+
  scale_color_brewer(name = "Daily workload capacity:",
                     palette="RdPu")+
  scale_y_continuous(expand=c(0,0),
                     limits = c(0, 8), 
                     breaks = c(1,3,5,7,7.68))+
  scale_x_continuous(expand=c(0,0),
                     limits = c(0, 105), 
                     breaks = seq(0,100,20))+
  geom_segment(aes(x=0,xend=79,y=7.68,yend=7.68),color="black",linetype=3)+
  annotate("text", x = 30, y = 7.3, size=4.2, label = expression(paste("average infectious period ", "(1/", gamma[1],")")))+
  theme_classic()+
  theme(legend.position=c(0.3, 0.55),
        legend.background = element_rect(fill='transparent'),
        text = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12)
  )